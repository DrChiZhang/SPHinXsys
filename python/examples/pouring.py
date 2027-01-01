"""Pour water from a cup into a bowl, with a different rotation speed in each environment.

usage: PYTHONPATH=<build folder>/python python pouring.py [number of environments] [folder for ParaView files]
"""
import sys
import time

import numpy as np

import hyle

num_envs = int(sys.argv[1]) if len(sys.argv) > 1 else 8
folder = sys.argv[2] if len(sys.argv) > 2 else None

dp = 0.005  # m
wall = 4 * dp
cup_position = np.array([0.0, 0.0, 0.20])
cup_radius, cup_height, water_height = 0.035, 0.10, 0.06
bowl_position = np.array([0.07, 0.0, 0.0])  # the slow end of the stream falls below the rim of the cup
bowl_radius, bowl_height = 0.07, 0.08


def container(position, radius, height):
    """A cylinder which is open at the top."""
    top = position + (0, 0, height)
    return (hyle.cylinder(position - (0, 0, wall), top, radius + wall)
            - hyle.cylinder(position, top + (0, 0, dp), radius))


scene = hyle.Scene(lower=(-0.16, -0.12, -wall - 4 * dp), upper=(0.24, 0.12, 0.48), spacing=dp, num_envs=num_envs)
scene.set_fluid(hyle.cylinder(cup_position, cup_position + (0, 0, water_height), cup_radius),
                density=1000.0, max_speed=2.0, viscosity=1.0e-3)
# spilled water stays on the floor inside of the rim
floor = hyle.box((-0.16, -0.12, -wall - 4 * dp), (0.24, 0.12, 0.02)) - hyle.box((-0.14, -0.10, -wall), (0.22, 0.10, 0.03))
scene.add_solid("floor", floor)
scene.add_solid("bowl", container(bowl_position, bowl_radius, bowl_height))
scene.add_solid("cup", container(cup_position, cup_radius, cup_height), moving=True,
                center=cup_position + (cup_radius, 0, cup_height))  # rotates about its rim
simulation = scene.build()
print(f"{num_envs} environments, {simulation.fluid.particles_per_env} particles of water in each of them")

angle = np.radians(120)
speeds = np.linspace(1.0, 3.0, num_envs)  # rad/s
interval = 0.05
start = time.time()
for step in range(50):
    remaining = angle - simulation.env_times * speeds
    angular_velocity = np.zeros((num_envs, 3))
    angular_velocity[:, 1] = np.clip(remaining / interval, 0.0, speeds)
    simulation.set_velocity("cup", angular_velocity=angular_velocity)
    simulation.step(interval)
    if folder:
        simulation.write_vtp(folder)
elapsed = time.time() - start

position = simulation.fluid.ordered("Position").numpy()
in_bowl = ((np.linalg.norm(position[:, :, :2] - bowl_position[:2], axis=2) < bowl_radius)
           & (position[:, :, 2] > 0) & (position[:, :, 2] < bowl_height)).mean(axis=1)
in_cup_or_air = (position[:, :, 2] > bowl_height).mean(axis=1)
for k in range(num_envs):
    print(f"rotation {speeds[k]:.2f} rad/s: {100 * in_bowl[k]:5.1f} % in the bowl, {100 * in_cup_or_air[k]:5.1f} % above it")
print(f"{simulation.time:.1f} s simulated in {elapsed:.1f} s, {simulation.acoustic_steps} time steps")
