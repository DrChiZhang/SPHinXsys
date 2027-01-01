"""Record episodes of a robot pouring water, successful and failed ones, in the format IRE-v1.

usage: PYTHONPATH=<build folder>/python HYLE_ROBOT_MODELS=<folder of mujoco_menagerie> MUJOCO_GL=egl \\
       python record_pouring.py <folder for the data> <session id> [number of episodes] [first seed] [arm] [gripper] [environments]

The motion is a script with random parameters, which depend only on the seed of the episode. Each seed is one layout.
Seeds whose motion is not possible for the robot are skipped. They are listed in session.json.
"""
import itertools
import json
import os
import sys
import time

import numpy as np

import hyle
from hyle import robot
from hyle.recording import Recorder, pose
from pouring_task import FAILURE_RULES, SUCCESS_CRITERIA, Parameters, PouringTask, evaluate, phases

RATE = 25  # 1/s
DURATION = 8.4  # s


def plan(task, seeds):
    """Targets of the gripper and of the joints at all steps"""
    parameters = Parameters.sample(seeds)
    targets = [task.target(t, parameters) for t in np.arange(1, round(DURATION * RATE) + 1) / RATE]
    return targets, task.simulation.inverse_kinematics_path([target[0] for target in targets], [target[1] for target in targets])


def choose(task, candidates, skipped):
    """The next seeds with a motion which is possible, and this motion. The others are added to ``skipped``."""
    seeds = [next(candidates) for _ in range(task.num_envs)]
    while True:
        try:
            return seeds, plan(task, seeds)
        except robot.UnreachableError as error:
            skipped.extend(seeds[env] for env in error.environments)
            if len(skipped) > 1000:
                raise
            for env in error.environments:
                seeds[env] = next(candidates)


def run(task, seeds, recorder=None, motion=None):
    """Runs one episode in each environment and returns the actions, the outcomes and the time for the steps."""
    simulation, parameters, num_envs = task.simulation, Parameters.sample(seeds), task.num_envs
    targets, path = motion or plan(task, seeds)
    simulation.reset()
    simulation.set_joint_positions(path[0])
    if recorder:
        for env, seed in enumerate(seeds):
            values = {name: float(getattr(parameters, name)[env]) for name in ("speed", "shift", "depth")}
            recorder.begin_episode(
                env, f"pouring_seed{seed:06d}", "scripted", {"name": "pour_cup_into_bowl", "instruction": task.instruction},
                {"layout_id": int(seed), "split": "train", "params": {"script": values, "objects": "always at the same places"}},
                seed=int(seed), group_id="initial_state_0",
                missing_fields={"outcome.milestones.released": "the cup is not released in this task"})
    clock, states, failed = time.time(), [task.state()], []
    for k in range(len(targets)):
        position, matrix, closing = targets[k]
        if recorder:
            for env in range(num_envs):
                raw = np.append(pose(position[env], matrix[env]), closing)
                recorder.log_step(env, path[k, env], closing, raw, "scripted", states[-1][env], (position[env], matrix[env]))
        simulation.set_joint_targets(path[k])
        simulation.set_gripper(closing)
        try:
            simulation.step(1 / RATE)
        except hyle.DivergenceError as error:
            failed = error.environments
            break
        states.append(task.state())
    wall, outcomes = time.time() - clock, []
    for env in range(num_envs):
        history = [state[env] for state in states]
        outcome = evaluate(history)
        if failed:  # the other environments are stopped, too
            outcome.update(success=False, failure_type="simulation_failed" if env in failed else "stopped_with_another_environment")
        outcomes.append(outcome)
        if recorder:
            termination = "exception" if failed else "success" if outcome["success"] else "max_steps"
            recorder.end_episode(env, termination, outcome, phases(history), None if failed else history[-1])
    return path, outcomes, wall


if __name__ == "__main__":
    root, session_id = sys.argv[1:3]
    episodes = int(sys.argv[3]) if len(sys.argv) > 3 else 8
    first = int(sys.argv[4]) if len(sys.argv) > 4 else 0
    arm = sys.argv[5] if len(sys.argv) > 5 else "panda"
    gripper = sys.argv[6] if len(sys.argv) > 6 else "panda_hand"
    num_envs = int(sys.argv[7]) if len(sys.argv) > 7 else min(episodes, 8)
    task = PouringTask(arm, gripper, num_envs)
    recorder = Recorder(task.simulation)
    folder = recorder.begin_session(
        root, session_id, "scripted", RATE, "abs_arm_joint+abs_hand_closing", SUCCESS_CRITERIA, os.path.dirname(os.path.abspath(__file__)),
        max_steps=round(DURATION * RATE), scene="pouring_task.py", failure_rules=FAILURE_RULES,
        raw_action_space="script: pose of the grasp frame (position, quaternion) and closing of the gripper, converted by inverse kinematics")
    candidates, skipped = itertools.count(first), []
    for _ in range(0, episodes, num_envs):  # complete batches
        seeds, motion = choose(task, candidates, skipped)
        _, outcomes, wall = run(task, seeds, recorder, motion)
        for seed, outcome in zip(seeds, outcomes):
            print(f"seed {seed}: {'success' if outcome['success'] else outcome['failure_type']}, "
                  f"{100 * outcome['metrics']['water_in_bowl']:.0f} % in the bowl", flush=True)
        print(f"{num_envs} episodes in {wall:.0f} s", flush=True)
    clock = time.time()
    recorder.end_session(skipped_seeds=skipped)
    print(f"waited {time.time() - clock:.0f} s for the videos, skipped seeds: {skipped}\n{json.dumps(folder)}")
