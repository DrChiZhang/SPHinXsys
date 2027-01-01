"""Check the files of a session in the format IRE-v1 and write VALIDATION.md.

usage: python validate_ire.py <folder of the session> [file with additional text for VALIDATION.md]
Requires pyarrow, and imageio-ffmpeg or ffmpeg to count the images. Returns 1 if there is an error.
"""
import glob
import json
import os
import re
import subprocess
import sys

import numpy as np
import pyarrow.parquet

SESSION = ("format", "session_id", "purpose", "created_at", "code_version", "command", "robot", "units", "cameras", "sim", "control",
           "success_criteria", "notes")
EPISODE = ("episode_id", "source", "policy", "task", "layout", "group_id", "parent", "n_steps", "termination", "outcome", "missing_fields", "timing")
PURPOSES = ("demo_replay", "noisy_replay", "policy_eval", "rl_sample", "human_teleop_sim", "intervention", "scripted", "real_eval")
TERMINATIONS = ("success", "max_steps", "exception", "manual_stop", "safety_stop")
ACTIONS = ("action.cmd.arm_q", "action.cmd.hand", "action.cmd_raw", "action.source")


def ffmpeg():
    try:
        import imageio_ffmpeg
        return imageio_ffmpeg.get_ffmpeg_exe()
    except ImportError:
        return "ffmpeg"


def count_images(file):
    result = subprocess.run((ffmpeg(), "-i", file, "-map", "0:v", "-f", "null", "-"), capture_output=True, text=True)
    counts = re.findall(r"frame=\s*(\d+)", result.stderr)
    return int(counts[-1]) if result.returncode == 0 and counts else None


def check_episode(folder, session):
    """The errors, the description and the size of an episode. If values can not be compared, that is an error as well."""
    errors, result = [], {}
    try:
        compare(folder, session, errors, result)
    except (OSError, KeyError, ValueError, IndexError, TypeError) as error:
        errors.append(f"{os.path.basename(folder)}: the check stopped with {type(error).__name__}: {error}")
    files = glob.glob(os.path.join(folder, "**", "*.*"), recursive=True)
    return errors, result.get("episode"), sum(os.path.getsize(file) for file in files)


def compare(folder, session, errors, result):
    def check(condition, message):
        if not condition:
            errors.append(f"{os.path.basename(folder)}: {message}")

    with open(os.path.join(folder, "episode.json")) as file:
        episode = result["episode"] = json.load(file)
    with open(os.path.join(folder, "segments.json")) as file:
        segments = json.load(file)
    table = pyarrow.parquet.read_table(os.path.join(folder, "steps.parquet"))
    steps, rows = table.to_pydict(), table.num_rows
    chunks = pyarrow.parquet.read_table(os.path.join(folder, "chunks.parquet")).to_pylist()
    missing = episode.get("missing_fields", {})
    for name in EPISODE:
        check(name in episode, f"there is no '{name}' in episode.json")
        check(episode.get(name) is not None or name in missing, f"'{name}' is empty without a reason in missing_fields")
    check(episode["episode_id"] == os.path.basename(folder), "the name of the folder is not the episode_id")
    check(episode["termination"] in TERMINATIONS, f"unknown termination {episode['termination']}")
    check(episode["outcome"]["success"] != bool(episode["outcome"]["failure_type"]), "a failure needs a failure_type, and only a failure")
    # rows
    check(rows == episode["n_steps"] + 1, f"{rows} rows for {episode['n_steps']} steps")
    check(steps["step_index"] == list(range(rows)), "step_index does not count the rows")
    check(steps["is_terminal_obs"] == [False] * (rows - 1) + [True], "only the last row has to be the terminal observation")
    # videos
    for name in session["cameras"]:
        file = os.path.join(folder, "videos", name + ".mp4")
        check(steps["obs.image_frame." + name] == list(range(rows)), f"the images of {name} do not fit to the rows")
        images = count_images(file) if os.path.exists(file) else None
        check(images == rows, f"{images} images of {name} for {rows} rows")
    # values
    interval = np.diff(steps["t_sim"])
    check(np.allclose(interval, 1 / session["control"]["rate_hz"], rtol=1e-3), "t_sim does not fit to the rate of the control")
    for name in ACTIONS:
        check(all(value is not None for value in steps[name][:-1]), f"{name} is missing in a row")
    for name in (name for name in steps if name.startswith(("action.", "receipt."))):
        check(steps[name][-1] is None, f"{name} is given for the terminal observation")
    for name in (name for name in steps if name.startswith(("obs.state.", "action.cmd", "privileged.obj_pose."))):
        values = [value for value in steps[name] if value is not None]
        check(len({len(value) for value in values}) == 1, f"the length of {name} changes")
        check(all(np.isfinite(value).all() for value in values), f"{name} is not finite")
    # receipts are what is observed next
    for name in ("arm_q", "hand", "ee_pose"):
        check(steps[f"receipt.reached.{name}"][:-1] == steps[f"obs.state.{name}"][1:], f"receipt.reached.{name} is not the next observation")
    # units
    check(len(steps["obs.state.arm_q"][0]) == session["robot"]["dof"]["arm"], "the joints do not fit to session.json")
    check(session["units"]["arm_joint"] == "rad" and np.abs(steps["obs.state.arm_q"]).max() < 2.1 * np.pi, "joint positions are not in rad")
    hand = np.array(steps["action.cmd.hand"][:-1])
    check(session["units"]["hand_cmd"] == "closing_0_open_1_closed" and hand.min() >= 0 and hand.max() <= 1, "hand commands are not in [0, 1]")
    # inferences
    for index, chunk in enumerate(chunks):
        end = chunks[index + 1]["start_step"] if index + 1 < len(chunks) else rows - 1
        part = slice(chunk["start_step"], end)
        check(chunk["chunk_index"] == index and len(chunk["pred_actions"]) == chunk["pred_len"] >= chunk["exec_len"], f"chunk {index} is not consistent")
        check(0 < end - chunk["start_step"] <= chunk["exec_len"], f"chunk {index} does not fit to the executed steps")
        check(steps["action.chunk_index"][part] == [index] * (end - chunk["start_step"])
              and steps["action.index_in_chunk"][part] == list(range(end - chunk["start_step"])), f"the rows do not refer to chunk {index}")
        check("privileged" not in chunk["policy_inputs_ref"], f"chunk {index} uses privileged values")
    check(bool(chunks) or "chunks" in missing, "there are no chunks and no reason in missing_fields")
    # phases
    ends = [0] + [segment["end"] for segment in segments["segments"]]
    check([segment["start"] for segment in segments["segments"]] == ends[:-1] and ends[-1] == rows, "the segments do not cover the rows")


def validate(folder):
    with open(os.path.join(folder, "session.json")) as file:
        session = json.load(file)
    errors = [f"there is no '{name}' in session.json" for name in SESSION if name not in session]
    if session["format"] != "IRE-v1" or session["purpose"] not in PURPOSES:
        errors.append("unknown format or purpose")
    if not session["code_version"]:
        errors.append("the version of the code is unknown")
    episodes, sizes = [], []
    for path in sorted(glob.glob(os.path.join(folder, "episodes", "*"))):
        found, episode, size = check_episode(path, session)
        errors += found
        if episode is not None:
            episodes.append(episode)
            sizes.append(size)
    manifest = pyarrow.parquet.read_table(os.path.join(folder, "manifest.parquet")).to_pylist()
    expected = sorted((episode["episode_id"], episode["outcome"]["success"], episode["n_steps"]) for episode in episodes)
    if sorted((row["episode_id"], row["success"], row["n_steps"]) for row in manifest) != expected:
        errors.append("manifest.parquet does not fit to the episodes")
    return session, episodes, sizes, errors


def report(session, episodes, sizes, errors, text):
    lines = [f"# Validation of {session['session_id']}", "", f"Code: {session['code_version']}", "",
             f"Result: {'no errors' if not errors else f'{len(errors)} errors'} in {len(episodes)} episodes, "
             f"{np.mean(sizes) / 1e6 if sizes else 0:.2f} MB for each of them", ""] + [f"- {error}" for error in errors]
    lines += ["", "| Outcome | Episodes |", "|---|---:|"]
    outcomes = [episode["outcome"]["failure_type"] or "success" for episode in episodes]
    lines += [f"| {name} | {outcomes.count(name)} |" for name in sorted(set(outcomes))]
    lines += ["", "## Rules", "", f"Success: {session['success_criteria']}", ""]
    lines += [f"- {name}: {rule}" for name, rule in session.get("failure_rules", {}).items()]
    missing = {(name, reason) for episode in episodes for name, reason in episode["missing_fields"].items()}
    lines += ["", "## Missing fields", ""] + [f"- {name}: {reason}" for name, reason in sorted(missing)]
    return "\n".join(lines) + "\n" + text


if __name__ == "__main__":
    extra = ""
    if len(sys.argv) > 2:
        with open(sys.argv[2]) as source:
            extra = "\n" + source.read()
    result = validate(sys.argv[1])
    with open(os.path.join(sys.argv[1], "VALIDATION.md"), "w") as target:
        target.write(report(*result, extra))
    print(report(*result, ""))
    sys.exit(1 if result[-1] else 0)
