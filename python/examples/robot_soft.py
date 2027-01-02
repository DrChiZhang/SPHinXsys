"""A robot grips a soft cube and puts it on a plate, or presses a probe into a soft pad, with other parameters in each environment.

usage: PYTHONPATH=<build folder>/python HYLE_ROBOT_MODELS=<folder of mujoco_menagerie> \\
       python robot_soft.py <gripping or pressing> [arm] [gripper] [number of environments] [folder for images]
Arms are panda, fr3 and ur5e, grippers panda_hand and robotiq_2f85.
"""
import os
import sys
import time

import numpy as np

import gripping_task
import pressing_task

name = sys.argv[1] if len(sys.argv) > 1 else "gripping"
arm = sys.argv[2] if len(sys.argv) > 2 else "panda"
gripper = sys.argv[3] if len(sys.argv) > 3 else "panda_hand"
num_envs = int(sys.argv[4]) if len(sys.argv) > 4 else 4
folder = sys.argv[5] if len(sys.argv) > 5 else None  # needs matplotlib, and MUJOCO_GL=egl without a display

same = np.ones(num_envs)
if name == "gripping":
    task = gripping_task.GrippingTask(arm, gripper, num_envs)
    parameters = gripping_task.Parameters(gap=np.linspace(0.039, 0.024, num_envs), shift=0.0 * same, duration=1.2 * same)
else:
    task = pressing_task.PressingTask(arm, gripper, num_envs)
    parameters = pressing_task.Parameters(depth=np.linspace(0.005, 0.016, num_envs), along=0.0 * same, across=0.0 * same, holding=0.8 * same)
simulation, interval = task.simulation, 0.02
times = np.arange(interval, task.duration + 1e-6, interval)
targets = [task.target(t, parameters) for t in times]
path = simulation.inverse_kinematics_path([target[0] for target in targets], [target[1] for target in targets])
simulation.set_joint_positions(path[0])
if folder:
    import matplotlib.image
    os.makedirs(folder, exist_ok=True)
clock, states = time.time(), []
for k, t in enumerate(times):
    simulation.set_joint_targets(path[k])
    simulation.set_gripper(targets[k][2])
    simulation.step(interval)
    if k % 2 == 1:
        states.append(task.state())
    if folder and k % 5 == 4:
        matplotlib.image.imsave(f"{folder}/{k // 5:04d}.png", simulation.render(num_envs // 2, "front"))
    if k % 25 == 24:
        print(f"{t:.1f} s, environment {num_envs // 2}: " + ", ".join(
            f"{key} {np.round(value, 4).tolist()}" for key, value in states[-1][num_envs // 2].items()), flush=True)
print(f"{arm} with {gripper}, {num_envs} environments with {simulation.particles.particles_per_env} particles, "
      f"{simulation.liquid.acoustic_steps} steps, {times[-1]:.1f} s simulated in {time.time() - clock:.0f} s")
for env in range(num_envs):
    outcome = task.module.evaluate([state[env] for state in states])
    print(", ".join(f"{key} {value[env]:.4g}" for key, value in vars(parameters).items()) + f": {outcome['failure_type'] or 'success'}, "
          + ", ".join(f"{key} {value:.3g}" for key, value in outcome["metrics"].items()))
