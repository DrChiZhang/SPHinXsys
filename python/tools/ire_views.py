"""Convert a session in the format IRE-v1, which is not changed, for training.

usage: python ire_views.py sft <folder of the session> <new folder>
       python ire_views.py icl <folder of the session> <new folder> [number of chunks, 12] [steps in a chunk]

sft: observations and actions of the successful episodes, arranged as a LeRobot dataset v2.1.
icl: for all episodes, a sequence of chunks with the observation, the actions, what was reached and the next observation.
     Omitted steps are given explicitly. Most chunks begin at the phases, which are not named in the result.
No view contains privileged values. The outcome is only in separate entries for the selection of the episodes.
"""
import json
import os
import subprocess
import sys

import numpy as np
import pyarrow
import pyarrow.parquet

from validate_ire import count_images, ffmpeg

STATES = ("obs.state.arm_q", "obs.state.hand")
COMMANDS = ("action.cmd.arm_q", "action.cmd.hand")
RECEIPTS = ("receipt.reached.arm_q", "receipt.reached.hand", "receipt.reached.ee_pose", "receipt.tracking_err.arm_q",
            "receipt.tracking_err.hand", "receipt.controller_event")


def read(path):
    with open(path) as file:
        return json.load(file)


def write(path, value):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as file:
        json.dump(value, file, indent=1, ensure_ascii=False)


def episodes(session):
    for name in sorted(os.listdir(os.path.join(session, "episodes"))):
        folder = os.path.join(session, "episodes", name)
        # the columns are chosen here, so that privileged values are never read
        columns = [column for column in pyarrow.parquet.read_schema(os.path.join(folder, "steps.parquet")).names
                   if not column.startswith("privileged.")]
        yield folder, read(os.path.join(folder, "episode.json")), pyarrow.parquet.read_table(
            os.path.join(folder, "steps.parquet"), columns=columns).to_pydict()


def statistics(values):
    values = np.asarray(values, float).reshape(len(values), -1)
    return {"min": values.min(0).tolist(), "max": values.max(0).tolist(), "mean": values.mean(0).tolist(),
            "std": values.std(0).tolist(), "count": [len(values)]}


def to_sft_view(session, output):
    description = read(os.path.join(session, "session.json"))
    joints, rate = description["robot"]["arm_joint_names"] + ["hand_closing"], description["control"]["rate_hz"]
    tasks, lengths, lines, stats, total = [], [], [], [], 0
    for folder, episode, steps in episodes(session):
        if not episode["outcome"]["success"]:
            continue
        number, count = len(lengths), episode["n_steps"]
        task = episode["task"]["instruction"]
        if task not in tasks:
            tasks.append(task)
        state, action = (np.hstack([np.array(steps[name][:count], np.float32) for name in names]) for names in (STATES, COMMANDS))
        columns = {"observation.state": state, "action": action, "timestamp": np.arange(count, dtype=np.float32) / rate,
                   "frame_index": np.arange(count), "episode_index": np.full(count, number), "index": np.arange(total, total + count),
                   "task_index": np.full(count, tasks.index(task))}
        file = os.path.join(output, "data", "chunk-000", f"episode_{number:06d}.parquet")
        os.makedirs(os.path.dirname(file), exist_ok=True)
        floats = pyarrow.list_(pyarrow.float32(), len(joints))
        pyarrow.parquet.write_table(pyarrow.table({name: pyarrow.array(value.tolist(), floats) if value.ndim == 2 else value
                                                   for name, value in columns.items()}), file)
        for name in description["cameras"]:  # without the image of the last observation, for which there is no action
            video = os.path.join(output, "videos", "chunk-000", f"observation.images.{name}", f"episode_{number:06d}.mp4")
            os.makedirs(os.path.dirname(video), exist_ok=True)
            subprocess.run((ffmpeg(), "-y", "-loglevel", "error", "-i", os.path.join(folder, "videos", name + ".mp4"),
                            "-frames:v", str(count), "-c", "copy", video), check=True)
            if count_images(video) != count:
                raise RuntimeError(f"{video} does not have {count} images")
        lines.append({"episode_index": number, "tasks": [task], "length": count, "source_episode_id": episode["episode_id"]})
        stats.append({"episode_index": number, "stats": {name: statistics(value) for name, value in columns.items()}})
        lengths.append(count)
        total += count
    vector = {"dtype": "float32", "shape": [len(joints)], "names": joints}
    features = {"observation.state": vector, "action": vector}
    for name, camera in description["cameras"].items():
        width, height = camera["resolution"]
        features[f"observation.images.{name}"] = {
            "dtype": "video", "shape": [height, width, 3], "names": ["height", "width", "channels"],
            "info": {"video.fps": rate, "video.height": height, "video.width": width, "video.channels": 3, "video.codec": "h264",
                     "video.pix_fmt": "yuv420p", "video.is_depth_map": False, "has_audio": False}}
    features["timestamp"] = {"dtype": "float32", "shape": [1], "names": None}
    features.update({name: {"dtype": "int64", "shape": [1], "names": None} for name in ("frame_index", "episode_index", "index", "task_index")})
    write(os.path.join(output, "meta", "info.json"), {
        "codebase_version": "v2.1", "robot_type": description["robot"]["name"], "total_episodes": len(lengths), "total_frames": total,
        "total_tasks": len(tasks), "total_videos": len(lengths) * len(description["cameras"]), "total_chunks": 1, "chunks_size": 1000,
        "fps": rate, "splits": {"train": f"0:{len(lengths)}"}, "data_path": "data/chunk-{episode_chunk:03d}/episode_{episode_index:06d}.parquet",
        "video_path": "videos/chunk-{episode_chunk:03d}/{video_key}/episode_{episode_index:06d}.mp4", "features": features})
    for name, entries in (("episodes", lines), ("episodes_stats", stats), ("tasks", [{"task_index": k, "task": t} for k, t in enumerate(tasks)])):
        with open(os.path.join(output, "meta", name + ".jsonl"), "w") as file:
            file.writelines(json.dumps(entry) + "\n" for entry in entries)
    return len(lengths)


def key_steps(boundaries, count, chunks, length):
    """First steps of chunks which do not overlap: at the phases, and then in the middle of the largest gaps."""
    starts = []
    for step in boundaries:
        step = min(step, count - length)
        if step >= 0 and all(abs(step - other) >= length for other in starts) and len(starts) < chunks:
            starts.append(step)
    while len(starts) < chunks:
        ordered = sorted(starts)
        gaps = [(b - a, a) for a, b in zip([0] + [start + length for start in ordered], ordered + [count])]
        size, begin = max(gaps)
        if size < length:
            break
        starts.append(begin + (size - length) // 2)
    return sorted(starts)


def to_icl_view(session, output, chunks=12, length=None):
    description = read(os.path.join(session, "session.json"))
    length = length or description["control"]["chunk_exec"] or 10
    outcomes = []
    for folder, episode, steps in episodes(session):
        count, sequence, done = episode["n_steps"], [], 0

        def observation(step):
            return {"step": step, "state": {name.removeprefix("obs.state."): steps[name][step] for name in steps if name.startswith("obs.state.")},
                    "images": {name: {"video": os.path.relpath(os.path.join(folder, "videos", name + ".mp4"), session), "frame": step}
                               for name in description["cameras"]}}

        boundaries = [segment["start"] for segment in read(os.path.join(folder, "segments.json"))["segments"]]
        for start in key_steps(boundaries, count, chunks, length):
            if start > done:
                sequence.append({"type": "gap", "omitted_steps": [done, start]})
            done = start + length
            part = range(start, done)
            sequence.append({"type": "chunk", "steps": [start, done], "observation": observation(start),
                             "actions": {name.removeprefix("action.cmd."): [steps[name][k] for k in part] for name in COMMANDS},
                             "receipt": {name.removeprefix("receipt."): [steps[name][k] for k in part] for name in RECEIPTS},
                             "next_observation": observation(done)})
        if done < count:
            sequence.append({"type": "gap", "omitted_steps": [done, count]})
        write(os.path.join(output, episode["episode_id"] + ".json"),
              {"instruction": episode["task"]["instruction"], "units": description["units"], "rate_hz": description["control"]["rate_hz"],
               "n_steps": count, "sequence": sequence})
        outcomes.append({"episode_id": episode["episode_id"], "success": episode["outcome"]["success"], "failure_type": episode["outcome"]["failure_type"]})
    write(os.path.join(output, "outcomes.json"), {"note": "only for the selection of episodes, not an input of a policy", "episodes": outcomes})
    return len(outcomes)


if __name__ == "__main__":
    kind, source, target = sys.argv[1:4]
    if os.path.exists(target):
        sys.exit(f"{target} exists already")
    number = to_sft_view(source, target) if kind == "sft" else to_icl_view(source, target, *map(int, sys.argv[4:6]))
    print(f"{number} episodes")
