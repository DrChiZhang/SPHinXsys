"""A robot grasps a scoop, takes sand from a bin and puts it into a bowl, with another depth in each environment.

usage: PYTHONPATH=<build folder>/python HYLE_ROBOT_MODELS=<folder of mujoco_menagerie> \\
       python robot_scooping.py [arm] [gripper] [number of environments] [folder for images]
Arms are panda, fr3 and ur5e, grippers panda_hand and robotiq_2f85.
"""
import os
import sys
import time

import numpy as np

from scooping_task import CAPACITY, Parameters, ScoopingTask, evaluate

arm = sys.argv[1] if len(sys.argv) > 1 else "panda"
gripper = sys.argv[2] if len(sys.argv) > 2 else "panda_hand"
num_envs = int(sys.argv[3]) if len(sys.argv) > 3 else 4
folder = sys.argv[4] if len(sys.argv) > 4 else None  # needs matplotlib, and MUJOCO_GL=egl without a display

task = ScoopingTask(arm, gripper, num_envs)
simulation, same = task.simulation, np.ones(num_envs)
parameters = Parameters(depth=np.linspace(0.012, 0.036, num_envs), length=0.05 * same, duration=1.4 * same, shift=0.0 * same)
interval = 0.02
times = np.arange(interval, task.duration + 1e-6, interval)
targets = [task.target(t, parameters) for t in times]
path = simulation.inverse_kinematics_path([position for position, _, _ in targets], [matrix for _, matrix, _ in targets])
simulation.set_joint_positions(path[0])
if folder:
    import matplotlib.image
    os.makedirs(folder, exist_ok=True)
clock, states = time.time(), []
for k, t in enumerate(times):
    simulation.set_joint_targets(path[k])
    simulation.set_gripper(targets[k][2])
    simulation.step(interval)
    if k % 5 == 4:
        states.append(task.state())
        if folder:
            matplotlib.image.imsave(f"{folder}/{k // 5:04d}.png", simulation.render(num_envs - 1, "front"))
    if k % 25 == 24:
        state = states[-1][-1]
        print(f"{t:.1f} s: front edge at {1000 * state['bottom_height_m']:.0f} mm, {np.degrees(state['front_down_rad']):.0f} degrees downwards, "
              f"{1000 * state['sand_in_scoop_kg']:.0f} g in the scoop, force of the sand {np.round(state['sand_force_on_scoop_N'], 2)} N", flush=True)
print(f"{arm} with {gripper}, {num_envs} environments with {simulation.liquid.granular.particles_per_env} particles of sand, "
      f"{simulation.liquid.acoustic_steps} steps, capacity of the scoop {1000 * CAPACITY:.0f} g")
for env, depth in enumerate(parameters.depth):
    outcome = evaluate([state[env] for state in states])
    metrics = outcome["metrics"]
    print(f"depth {1000 * depth:.0f} mm: {1000 * metrics['sand_scooped_kg']:.0f} g scooped, {1000 * metrics['sand_in_bowl_kg']:.0f} g in the bowl, "
          f"{1000 * metrics['sand_elsewhere_kg']:.0f} g spilled, largest force {metrics['largest_force_N']:.1f} N, {outcome['failure_type'] or 'success'}")
print(f"{times[-1]:.1f} s simulated in {time.time() - clock:.0f} s")
