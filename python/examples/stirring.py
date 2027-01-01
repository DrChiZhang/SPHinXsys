"""Stir water with balls of different weight in a bowl and read the forces on the rod.

usage: PYTHONPATH=<build folder>/python python stirring.py [number of environments] [folder for ParaView files]
"""
import sys
import time

import numpy as np

import sphinxsys as sph

num_envs = int(sys.argv[1]) if len(sys.argv) > 1 else 8
folder = sys.argv[2] if len(sys.argv) > 2 else None

dp = 0.004  # m
wall = 4 * dp
radius, height, water_height = 0.06, 0.08, 0.05

scene = sph.Scene(lower=(-radius - wall,) * 2 + (-wall,), upper=(radius + wall,) * 2 + (0.14,), spacing=dp, num_envs=num_envs)
scene.set_fluid(sph.cylinder((0, 0, 0), (0, 0, water_height), radius), density=1000.0, max_speed=1.0, viscosity=1.0e-3)
scene.add_solid("bowl", sph.cylinder((0, 0, -wall), (0, 0, height), radius + wall)
                - sph.cylinder((0, 0, 0), (0, 0, height + dp), radius))
rod_position = 0.03
scene.add_solid("rod", sph.cylinder((rod_position, 0, 0.012), (rod_position, 0, 0.13), 0.008), moving=True, center=(0, 0, 0))
scene.add_solid("light ball", sph.sphere((-0.03, 0.02, water_height), 0.012), density=300.0)
scene.add_solid("heavy ball", sph.sphere((-0.03, -0.02, 0.0125), 0.012), density=2500.0)
simulation = scene.build()

speeds = np.linspace(2.0, 8.0, num_envs)  # rad/s
interval = 0.02
records = []
start = time.time()
for step in range(75):
    angular_velocity = np.zeros((num_envs, 3))
    angular_velocity[:, 2] = speeds * min(1.0, step / 15)  # slowly accelerated
    simulation.set_velocity("rod", angular_velocity=angular_velocity)
    simulation.step(interval)
    records.append(simulation.torques.numpy()[:, simulation.solid_names.index("rod"), 2])
    if folder:
        simulation.write_vtp(folder)
elapsed = time.time() - start

heights = simulation.translations.numpy()[:, :, 2] + [0, 0, water_height, 0.0125]
for k in range(num_envs):
    print(f"{speeds[k]:.1f} rad/s: torque of the water on the rod {1e3 * np.mean(records[-25:], axis=0)[k]:7.3f} mN m, "
          f"height of the light ball {1e3 * heights[k, 2]:5.1f} mm, of the heavy one {1e3 * heights[k, 3]:5.1f} mm")
print(f"{simulation.time:.1f} s simulated in {elapsed:.1f} s, {simulation.acoustic_steps} time steps")
