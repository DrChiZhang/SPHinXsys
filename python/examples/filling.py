"""Fill a cup from a faucet up to a different level in each environment. Liquid which misses the cup is removed."""
import sys

import numpy as np

import sphinxsys as sph

num_envs = int(sys.argv[1]) if len(sys.argv) > 1 else 8
dp, wall = 0.005, 0.02  # m
size, height = 0.08, 0.1  # m, inside of the cup

cup = (sph.box((-wall, -wall, -wall), (size + wall, size + wall, height))
       - sph.box((0, 0, 0), (size, size, height + wall)))
scene = sph.Scene(lower=(-0.05, -0.05, -0.05), upper=(0.13, 0.13, 0.2), spacing=dp, num_envs=num_envs)
scene.set_fluid(density=1000.0, max_speed=1.8, viscosity=1.0e-3)  # no liquid at the start, other than in the faucet
scene.add_solid("cup", cup)
scene.add_inlet("faucet", position=(0.04, 0.04, 0.17), direction=(0, 0, -1), radius=0.012, volume=6.0e-4)
scene.add_outlet((-0.05, -0.05, -0.05), (0.13, 0.13, -0.03))
simulation = scene.build()

target = np.linspace(1.0e-4, 4.0e-4, num_envs)  # m^3
speed = 0.5  # m/s
is_open = np.ones(num_envs, bool)
while simulation.time < 2.5:
    position = simulation.fluid.ordered("Position").numpy()
    active = simulation.fluid.ordered("Active").numpy() == 1
    in_cup = active & (position[..., 2] < height) & (np.abs(position[..., :2] - size / 2) < size / 2).all(axis=-1)
    volume = in_cup.sum(axis=1) * dp ** 3
    in_air = (active & (position[..., 2] >= height) & (position[..., 2] < 0.17)).sum(axis=1) * dp ** 3
    is_open &= volume + in_air < target
    simulation.set_inlet("faucet", np.where(is_open, speed, 0.0))
    simulation.step(0.02)

print("target (ml):", np.round(target * 1e6, 1))
print("in cup (ml):", np.round(volume * 1e6, 1))
