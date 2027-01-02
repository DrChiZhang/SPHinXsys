"""Records episodes of robots in the format IRE-v1, for imitation learning, reinforcement learning and the analysis of failures.

The recorder only reads the simulation. The images are drawn by other processes after the end of each episode.
Values which are only known in a simulation are in columns beginning with ``privileged.``. They must not be given to a policy.
Requires the packages pyarrow and mujoco, and imageio-ffmpeg or the program ffmpeg with H.264. ``python/tools/validate_ire.py`` checks the files.
"""
import hashlib
import json
import os
import subprocess
import sys
import time
from datetime import datetime

import mujoco
import numpy as np
import pyarrow
import pyarrow.parquet

from . import Error, drawing

_FLOATS = pyarrow.list_(pyarrow.float32())
_CHUNKS = pyarrow.schema([("chunk_index", pyarrow.int32()), ("start_step", pyarrow.int32()), ("pred_actions", pyarrow.list_(_FLOATS)),
                          ("pred_len", pyarrow.int32()), ("exec_len", pyarrow.int32()), ("inference_ms", pyarrow.float64()),
                          ("policy_inputs_ref", pyarrow.string()), ("aux", pyarrow.string())])


def code_version(folder):
    """The commit of the repository with the folder, and whether there are changes which are not in it"""
    def git(*arguments):
        return subprocess.run(("git", "-C", folder) + arguments, capture_output=True, text=True).stdout.strip()
    commit = git("rev-parse", "HEAD")
    return f"{commit}{' (dirty)' if git('status', '--porcelain', '--untracked-files=no') else ''}" if commit else None


def _write_json(path, value):
    with open(path, "w") as file:
        json.dump(value, file, indent=1, ensure_ascii=False, allow_nan=False)


def pose(position, matrix):
    """Position and quaternion (w, x, y, z)"""
    quaternion = np.zeros(4)
    mujoco.mju_mat2Quat(quaternion, np.ascontiguousarray(matrix, float).ravel())
    return np.concatenate((position, quaternion))


class Recorder:
    """Of several episodes at the same time, one for each environment of a :class:`hyle.robot.RobotSimulation`.

    In each step, call :meth:`log_step` before the action is executed, and :meth:`end_episode` after the last one."""

    def __init__(self, simulation, size=(320, 240), workers=4):
        """``size`` are the width and the height of the images, and ``workers`` the number of processes drawing them."""
        self._simulation = simulation
        self._size, self._workers = tuple(size), workers
        self._jobs, self._waiting, self._errors, self._episodes, self._manifest = [], [], [], {}, []
        self._folder = None

    # ------ session ------
    def begin_session(self, root, session_id, purpose, rate, action_space, success_criteria, code_folder, chunk=(None, None),
                      max_steps=None, scene="", notes="", **others):
        """Creates the folder ``root``/ire_v1/``session_id``. ``rate`` is that of the control (1/s)."""
        simulation, model = self._simulation, self._simulation.model
        self._folder = os.path.join(os.path.abspath(root), "ire_v1", session_id)
        if os.path.exists(self._folder):
            raise Error(f"the session {self._folder} exists already")
        os.makedirs(os.path.join(self._folder, "episodes"))
        self._model_file = os.path.join(self._folder, "model.mjb")  # also allows to draw the episodes again
        mujoco.mj_saveModel(model, self._model_file, None)
        arm, gripper = simulation.cell.arm, simulation.cell.gripper
        self._rate = rate
        self._session = {
            "format": "IRE-v1", "session_id": session_id, "purpose": purpose,
            "created_at": datetime.now().astimezone().isoformat(timespec="seconds"),
            "code_version": code_version(code_folder), "command": " ".join(sys.argv),
            "robot": {"name": f"{arm.file} + {gripper.file}", "arm": arm.file, "hand": gripper.file,
                      "dof": {"arm": len(simulation.arm_joints), "hand": 1}, "arm_joint_names": simulation.arm_joints},
            "units": {"arm_joint": "rad", "arm_joint_velocity": "rad/s", "arm_joint_torque": "N m",
                      "hand_cmd": "closing_0_open_1_closed", "position": "m", "angle": "rad", "quaternion": "w x y z", "force": "N"},
            "cameras": {name: self._camera(name) for name in simulation.cameras},
            "sim": {"engine": "mujoco", "soft and liquid" if simulation.soft_particles else "soft" if simulation.is_soft else "granular" if simulation.liquid.is_granular else "liquid": "hyle (SPH)", "scene": scene, "render": "simple",
                    "version": f"mujoco {mujoco.__version__}", "particle_spacing_m": simulation.liquid.spacing,
                    "exchange_interval_s": simulation.interval, "mujoco_timestep_s": model.opt.timestep},
            "control": {"rate_hz": rate, "action_space": action_space, "chunk_pred": chunk[0], "chunk_exec": chunk[1], "max_steps": max_steps},
            "success_criteria": success_criteria, "notes": notes, **others}
        _write_json(os.path.join(self._folder, "session.json"), self._session)
        return self._folder

    def _camera(self, name):
        model, (width, height) = self._simulation.model, self._size
        index = model.camera(name).id
        focal = 0.5 * height / np.tan(0.5 * np.radians(model.cam_fovy[index]))
        parent = model.body(model.cam_bodyid[index]).name
        matrix = np.zeros(9)
        mujoco.mju_quat2Mat(matrix, model.cam_quat[index])
        transform = np.eye(4)  # MuJoCo looks along -z and has y upwards
        transform[:3, :3], transform[:3, 3] = matrix.reshape(3, 3) @ np.diag([1.0, -1.0, -1.0]), model.cam_pos[index]
        camera = {"resolution": [width, height], "fps": self._rate,
                  "intrinsics": [[focal, 0, 0.5 * width], [0, focal, 0.5 * height], [0, 0, 1]],
                  "extrinsics_T_world_cam": transform.tolist() if parent == "world" else None,
                  "parent": parent, "extrinsics_T_parent_cam": transform.tolist(), "convention": "x right, y down, z forward"}
        camera["calib_id"] = "sim_" + hashlib.sha256(json.dumps(camera, sort_keys=True).encode()).hexdigest()[:12]
        return camera

    def end_session(self, **others):
        """Waits for the videos and writes the table of the episodes. ``others`` are added to the description of the session."""
        _write_json(os.path.join(self._folder, "session.json"), {**self._session, **others})
        self._start_jobs(wait=True)
        pyarrow.parquet.write_table(pyarrow.Table.from_pylist(self._manifest), os.path.join(self._folder, "manifest.parquet"))
        if self._errors:
            raise Error("some videos could not be written. All other data are complete, and the videos are written by\n"
                        f"python {drawing.__file__} <folder of the episode>\n" + "\n".join(self._errors))

    # ------ episodes ------
    def begin_episode(self, env, episode_id, source, task, layout, seed=None, policy=None, group_id=None, parent=None, missing_fields=None):
        """``task`` has the entries name and instruction, and ``layout`` layout_id, split and params."""
        if env in self._episodes:
            raise Error(f"the episode of environment {env} has not been ended")
        if os.path.exists(os.path.join(self._folder, "episodes", episode_id)):
            raise Error(f"the episode {episode_id} exists already")
        missing = {} if parent else {"parent": "not a replay of another episode"}
        if group_id is None:
            missing["group_id"] = "not given"
        if policy is None:
            missing.update({"policy": "the motion is not that of a policy", "chunks": "there is no inference of a model"})
        description = {"episode_id": episode_id, "source": source, "policy": policy, "task": task, "layout": layout,
                       "group_id": group_id, "seed": seed, "parent": parent}
        self._episodes[env] = {"description": description, "missing": {**missing, **(missing_fields or {})}, "rows": [], "chunks": [],
                               "states": [], "clock": time.time(), "start": self._simulation.data[env].time}

    def log_inference(self, env, predicted, executed, milliseconds, inputs, aux=None):
        """Before the first step for which the inference is used. ``inputs`` refers to the images and rows used."""
        episode, predicted = self._episodes[env], np.asarray(predicted, np.float32)
        episode["chunks"].append({"chunk_index": len(episode["chunks"]), "start_step": len(episode["rows"]), "pred_actions": predicted.tolist(),
                                  "pred_len": len(predicted), "exec_len": executed, "inference_ms": milliseconds,
                                  "policy_inputs_ref": json.dumps(inputs), "aux": None if aux is None else json.dumps(aux)})

    def log_step(self, env, joints, closing, raw, source, task_state, planned=None, intervention=False):
        """The observation now and the action which will be executed.

        ``joints`` and ``closing`` are the targets of the arm and the gripper, ``raw`` the output of the policy or the
        script from which they were computed, ``task_state`` a dictionary with privileged values, and ``planned``
        the pose (position, rotation matrix) which the grasp frame should have after the step."""
        episode = self._episodes[env]
        row = self._observe(env, task_state)
        row.update({"action.cmd.arm_q": np.asarray(joints, np.float32), "action.cmd.hand": np.float32([closing]),
                    "action.cmd_raw": np.asarray(raw, np.float32), "action.source": source, "intervention": intervention})
        if episode["chunks"]:
            row["action.chunk_index"] = len(episode["chunks"]) - 1
            row["action.index_in_chunk"] = len(episode["rows"]) - episode["chunks"][-1]["start_step"]
        row["_planned"] = planned
        episode["rows"].append(row)

    def _observe(self, env, task_state):
        simulation, episode = self._simulation, self._episodes[env]
        data, index = simulation.data[env], len(episode["rows"])
        position, matrix = (value[env] for value in simulation.grasp_pose())
        row = {"step_index": index, "t_sim": data.time - episode["start"],
               "obs.state.arm_q": simulation.joint_positions[env], "obs.state.arm_dq": simulation.joint_velocities[env],
               "obs.state.arm_torque": simulation.joint_torques[env], "obs.state.hand": simulation.gripper_closing[env:env + 1],
               "obs.state.ee_pose": pose(position, matrix)}
        row = {name: value.astype(np.float32) if isinstance(value, np.ndarray) else value for name, value in row.items()}
        for name in simulation.cameras:
            row["obs.image_frame." + name] = index
        for name in simulation.objects:
            row["privileged.obj_pose." + name] = pose(*(value[env] for value in simulation.object_pose(name))).astype(np.float32)
        contacts = [{"a": a.split("/")[-1], "b": b.split("/")[-1], "force": round(force, 4)}
                    for (a, b), force in simulation.contacts(env).items()]
        row.update({"privileged.contacts": json.dumps(contacts), "privileged.task_vars": json.dumps(task_state),
                    "is_terminal_obs": False, "intervention": False})
        episode["states"].append(simulation.snapshot(env))
        return row

    def end_episode(self, env, termination, outcome, segments, task_state=None):
        """``task_state`` is that after the last action. Without it, the last action was not completed, because the simulation
        failed, and the observation before it becomes the last one. ``outcome`` has the entries success, failure_type,
        milestones and metrics."""
        episode = self._episodes[env]
        rows = episode["rows"]
        if task_state is not None:
            rows.append(self._observe(env, task_state))
        actions = ("action.cmd.arm_q", "action.cmd.hand", "action.cmd_raw", "action.source", "action.chunk_index", "action.index_in_chunk")
        for row, after in zip(rows[:-1], rows[1:]):
            self._receipt(row, after)
        for name in actions + ("_planned",):
            rows[-1].pop(name, None)
        rows[-1]["is_terminal_obs"] = True
        description, count = episode["description"], len(rows) - 1
        folder = os.path.join(self._folder, "episodes", description["episode_id"])
        os.makedirs(os.path.join(folder, "videos"))
        pyarrow.parquet.write_table(self._table(rows), os.path.join(folder, "steps.parquet"))
        pyarrow.parquet.write_table(pyarrow.Table.from_pylist(episode["chunks"], schema=_CHUNKS), os.path.join(folder, "chunks.parquet"))
        _write_json(os.path.join(folder, "segments.json"), segments)
        timing = [chunk["inference_ms"] for chunk in episode["chunks"]]
        _write_json(os.path.join(folder, "episode.json"), {
            **description, "n_steps": count, "termination": termination, "outcome": outcome, "missing_fields": episode["missing"],
            "timing": {"sim_seconds": rows[-1]["t_sim"], "wall_seconds": round(time.time() - episode["clock"], 2),
                       "mean_inference_ms": float(np.mean(timing)) if timing else None}})
        self._manifest.append({
            "episode_id": description["episode_id"], "source": description["source"],
            "policy.checkpoint": (description["policy"] or {}).get("checkpoint", ""), "layout_id": description["layout"]["layout_id"],
            "split": description["layout"]["split"], "group_id": description["group_id"], "seed": description["seed"],
            "success": outcome["success"], "failure_type": outcome["failure_type"] or "", "n_steps": count,
            "cameras.calib_id": json.dumps({name: camera["calib_id"] for name, camera in self._session["cameras"].items()}),
            "render": "simple", "hand_cmd_units": self._session["units"]["hand_cmd"],
            **{"metrics." + name: value for name, value in outcome["metrics"].items()}})
        if self._simulation.cameras:
            states = episode["states"][:count + 1]
            np.savez(os.path.join(folder, "states.npz"), joints=[joints for joints, _ in states],
                     counts=[len(water) for _, water in states], positions=np.concatenate([water for _, water in states]))
            _write_json(os.path.join(folder, "videos.json"), {
                "model": self._model_file, "size": self._size, "cameras": self._simulation.cameras, "fps": self._rate,
                "spacing": self._simulation.liquid.spacing, "color": self._simulation.particle_color,
                "soft_particles": self._simulation.soft_particles, "output": os.path.join(folder, "videos")})
            self._waiting.append(folder)
            self._start_jobs()
        del self._episodes[env]

    def _receipt(self, row, after):
        """What was reached by the action of the row"""
        planned = row.pop("_planned")
        for name in ("arm_q", "hand"):
            reached = after["obs.state." + name]
            row["receipt.reached." + name] = reached
            row["receipt.tracking_err." + name] = np.float32(np.abs(reached - row["action.cmd." + name]).max())
        row["receipt.reached.ee_pose"] = reached = after["obs.state.ee_pose"]
        if planned is not None:
            target, angle = pose(*planned), np.zeros(3)
            mujoco.mju_subQuat(angle, target[3:], reached[3:].astype(float))
            row["receipt.tracking_err.ee_position"] = np.float32(np.linalg.norm(target[:3] - reached[:3]))
            row["receipt.tracking_err.ee_rotation"] = np.float32(np.linalg.norm(angle))
        limits, events = self._simulation.joint_limits, []
        if ((reached := after["obs.state.arm_q"]) <= limits[:, 0] + 1e-3).any() or (reached >= limits[:, 1] - 1e-3).any():
            events.append("joint_limit")
        if (np.abs(after["obs.state.arm_torque"]) >= 0.999 * self._simulation.torque_limits).any():
            events.append("torque_limit")
        row["receipt.controller_event"] = ",".join(events) or None

    @staticmethod
    def _table(rows):
        types = {"step_index": pyarrow.int32(), "t_sim": pyarrow.float64(), "is_terminal_obs": pyarrow.bool_(), "intervention": pyarrow.bool_(),
                 "action.chunk_index": pyarrow.int32(), "action.index_in_chunk": pyarrow.int32(), "action.source": pyarrow.string(),
                 "receipt.controller_event": pyarrow.string(), "privileged.contacts": pyarrow.string(), "privileged.task_vars": pyarrow.string()}
        names = list(dict.fromkeys(name for row in rows for name in row if not name.startswith("_")))
        names += [name for name in ("action.chunk_index", "action.index_in_chunk") if name not in names]
        arrays = []
        for name in names:
            kind = types.get(name) or (pyarrow.int32() if name.startswith("obs.image_frame.") else
                                       pyarrow.float32() if name.startswith("receipt.tracking_err.") else _FLOATS)
            arrays.append(pyarrow.array([row.get(name) for row in rows], kind))
        return pyarrow.table(arrays, names=names)

    def _start_jobs(self, wait=False):
        """Start processes for the videos of the episodes which have been ended."""
        while True:
            running = []
            for folder, process in self._jobs:
                if process.poll() is None:
                    running.append((folder, process))
                    continue
                message = process.stderr.read().decode()
                process.stderr.close()
                if process.returncode != 0:
                    self._errors.append(f"{folder}:\n{message}")
                else:
                    os.remove(os.path.join(folder, "states.npz"))
                    os.remove(os.path.join(folder, "videos.json"))
            self._jobs = running
            while self._waiting and len(self._jobs) < self._workers:
                folder = self._waiting.pop(0)
                self._jobs.append((folder, subprocess.Popen((sys.executable, drawing.__file__, folder), stderr=subprocess.PIPE,
                                                            env={"MUJOCO_GL": "egl", **os.environ})))
            if not wait or not self._jobs:
                return
            self._jobs[0][1].wait()
