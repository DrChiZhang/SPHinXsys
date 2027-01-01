"""A robot grasps a cup of water and pours it into a bowl, with a different speed in each environment.

usage: PYTHONPATH=<build folder>/python HYLE_ROBOT_MODELS=<folder of mujoco_menagerie> \\
       python robot_pouring.py [arm] [gripper] [number of environments] [folder for images]
Arms are panda, fr3 and ur5e, grippers panda_hand and robotiq_2f85.
"""
import os
import sys
import time

import numpy as np

from pouring_task import Parameters, PouringTask

arm = sys.argv[1] if len(sys.argv) > 1 else "panda"
gripper = sys.argv[2] if len(sys.argv) > 2 else "panda_hand"
num_envs = int(sys.argv[3]) if len(sys.argv) > 3 else 4
folder = sys.argv[4] if len(sys.argv) > 4 else None  # needs matplotlib, and MUJOCO_GL=egl without a display

task = PouringTask(arm, gripper, num_envs)
simulation = task.simulation
parameters = Parameters(speed=np.linspace(0.7, 1.4, num_envs), shift=np.zeros(num_envs), depth=np.zeros(num_envs))
interval = 0.02
times = np.arange(interval, 8.0 + 1e-6, interval)
targets = [task.target(t, parameters) for t in times]
path = simulation.inverse_kinematics_path([position for position, _, _ in targets], [matrix for _, matrix, _ in targets])
simulation.set_joint_positions(path[0])
if folder:
    import matplotlib.image
    os.makedirs(folder, exist_ok=True)
clock = time.time()
for k, t in enumerate(times):
    simulation.set_joint_targets(path[k])
    simulation.set_gripper(targets[k][2])
    simulation.step(interval)
    if folder and k % 5 == 4:
        matplotlib.image.imsave(f"{folder}/{k // 5:04d}.png", simulation.render(num_envs - 1, "front"))
    if k % 25 == 24:
        state, (_, tilt, _, _) = task.state()[0], task.plan(t, parameters)
        print(f"{t:.1f} s: cup lifted by {state['lift_height_m']:.3f} m, tilt {np.degrees(state['tilt_rad']):.0f} of "
              f"{np.degrees(tilt[0]):.0f} degrees, vertical force of the water {state['water_force_on_cup_N'][2]:.2f} N", flush=True)
print(f"{arm} with {gripper}, {num_envs} environments with {simulation.liquid.fluid.particles_per_env} particles of water")
for speed, state in zip(parameters.speed, task.state()):
    print(f"pouring speed {speed:.2f} rad/s: {100 * state['water_in_bowl']:.1f} % in the bowl, {100 * state['water_in_cup']:.1f} % in the cup")
print(f"{times[-1]:.1f} s simulated in {time.time() - clock:.0f} s")
