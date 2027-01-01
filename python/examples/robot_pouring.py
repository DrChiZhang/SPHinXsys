"""A robot grasps a cup of water and pours it into a bowl, with a different speed in each environment.

usage: PYTHONPATH=<build folder>/python HYLE_ROBOT_MODELS=<folder of mujoco_menagerie> \\
       python robot_pouring.py [arm] [gripper] [number of environments] [folder for images]
Arms are panda, fr3 and ur5e, grippers panda_hand and robotiq_2f85.
"""
import os
import sys
import time

import numpy as np

import hyle
from hyle import robot

arm = sys.argv[1] if len(sys.argv) > 1 else "panda"
gripper = sys.argv[2] if len(sys.argv) > 2 else "panda_hand"
num_envs = int(sys.argv[3]) if len(sys.argv) > 3 else 4
folder = sys.argv[4] if len(sys.argv) > 4 else None  # needs matplotlib, and MUJOCO_GL=egl without a display

dp = 0.003  # m
wall = 4 * dp
inner, height, water_height = 0.045, 0.084, 0.060  # of the cup, which has a square cross section
stand = 0.042  # height, so that the last link of the arm does not touch the table
base = stand + wall
cup = robot.open_box((-inner / 2, -inner / 2, base), (inner / 2, inner / 2, base + height), wall)
bowl_center = -0.23  # leaves space for the hand, which is 0.2 wide
bowl = robot.open_box((-0.054, bowl_center - 0.054, wall), (0.054, bowl_center + 0.054, wall + 0.048), wall)
table = [robot.Box((-0.12, -0.36, -wall), (0.12, 0.10, 0.0))]

scene = hyle.Scene(lower=(-0.15, -0.39, -wall - 12 * dp), upper=(0.15, 0.15, 0.36), spacing=dp, num_envs=num_envs)
scene.set_fluid(hyle.box((-inner / 2, -inner / 2, base), (inner / 2, inner / 2, base + water_height)),
                density=1000.0, max_speed=1.5, viscosity=1.0e-3)
scene.add_outlet((-0.15, -0.39, -wall - 12 * dp), (0.15, 0.15, -wall - 4 * dp))  # removes water which falls from the table
cell = robot.Cell(scene, arm, gripper, base=(-0.6, -0.05, 0.0))
cell.add_object("table", table)
cell.add_object("stand", [robot.Box((-0.045, -0.045, 0.0), (0.045, 0.045, stand))], liquid=False)
cell.add_object("bowl", bowl, color=(0.3, 0.5, 0.8, 1.0))
cell.add_object("cup", cup, mass=0.15, color=(0.9, 0.5, 0.2, 1.0))
simulation = cell.build()

center, _ = simulation.object_pose("cup")
center = center[0]
grasp_rotation = np.array([[0, 0, 1], [0, 1, 0], [-1, 0, 0]], float)  # approach along x, fingers move along y
grasp_offset = np.array([0.0, 0.0, stand + 0.055]) - center  # in the frame of the cup
lip = np.array([0.0, -inner / 2, base + height]) - center  # the edge over which the water flows
lip_target = np.array([0.0, bowl_center + 0.045, 0.19])
start_position = center + (0, 0, 0.13)
angle = np.radians(125)
pour_speeds = np.linspace(0.7, 1.4, num_envs)  # rad/s


def smooth(value):
    value = np.clip(value, 0.0, 1.0)
    return value * value * (3 - 2 * value)


def plan(t):
    """Position and tilt of the cup, distance of the gripper from the grasp and its control, for each environment"""
    position, tilt = np.tile(center, (num_envs, 1)), np.zeros(num_envs)
    distance = 0.12 * (1 - smooth(t / 1.0))
    closing = float(t > 1.1)
    position += smooth((t - 1.6) / 1.2) * (start_position - center)
    move = smooth((t - 2.6) / 1.6)
    position += move * (lip_target - lip - start_position)
    tilt = angle * smooth((t - 4.2) * pour_speeds / angle / 1.5)
    for env in range(num_envs):  # rotates about the lip
        position[env] += lip - robot.rotation((1, 0, 0), tilt[env]) @ lip if t > 4.2 else 0.0
    return position, tilt, distance, closing


def target(t):
    position, tilt, distance, closing = plan(t)
    rotations = np.array([robot.rotation((1, 0, 0), value) for value in tilt])
    grasp = position + rotations @ grasp_offset - distance * np.array([1.0, 0, 0])
    return grasp, rotations @ grasp_rotation, closing


if __name__ == "__main__":
    interval = 0.02
    times = np.arange(interval, 8.0 + 1e-6, interval)
    targets = [target(t) for t in times]
    path = simulation.inverse_kinematics_path([p for p, _, _ in targets], [r for _, r, _ in targets])
    simulation.set_joint_positions(path[0])
    clock = time.time()
    if folder:
        import matplotlib.image
        import mujoco
        os.makedirs(folder, exist_ok=True)
        camera = mujoco.MjvCamera()
        camera.lookat[:], camera.distance, camera.azimuth, camera.elevation = (-0.08, -0.12, 0.13), 0.85, 140, -18
    for k, t in enumerate(times):
        simulation.set_joint_targets(path[k])
        simulation.set_gripper(targets[k][2])
        simulation.step(interval)
        if folder and k % 5 == 4:
            matplotlib.image.imsave(f"{folder}/{k // 5:04d}.png", simulation.render(num_envs - 1, camera))
        if k % 25 == 24:
            position, matrix = simulation.object_pose("cup")
            planned, tilt, _, _ = plan(t)
            force = simulation.liquid.forces.numpy()[0, simulation.liquid.solid_names.index("cup")]
            print(f"{t:.1f} s: cup at {position[0].round(3)}, planned {planned[0].round(3)}, tilt "
                  f"{np.degrees(np.arccos(np.clip(matrix[0, 2, 2], -1, 1))):.0f} of {np.degrees(tilt[0]):.0f} degrees, "
                  f"vertical force of the water {force[2]:.2f} N", flush=True)
    water = simulation.liquid.fluid.ordered("Position").numpy()
    in_bowl = ((np.abs(water[:, :, 0]) < 0.054) & (np.abs(water[:, :, 1] - bowl_center) < 0.054)
               & (water[:, :, 2] > 0) & (water[:, :, 2] < wall + 0.048)).mean(axis=1)
    print(f"{arm} with {gripper}, {num_envs} environments with {simulation.liquid.fluid.particles_per_env} particles of water")
    for env in range(num_envs):
        print(f"pouring speed {pour_speeds[env]:.2f} rad/s: {100 * in_bowl[env]:.1f} % in the bowl")
    print(f"{times[-1]:.1f} s simulated in {time.time() - clock:.0f} s")
