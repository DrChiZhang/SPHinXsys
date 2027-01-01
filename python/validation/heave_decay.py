"""Heave decay of a floating sphere, for comparison with the experiment of Kramer et al.,
Energies 14 (2021) 269, https://www.mdpi.com/1996-1073/14/2/269.

usage: python heave_decay.py <spacing in m> <drop height in m> <output.npz> [maximum speed] [width of the tank] [duration]

The sphere is held until the water is at rest, moved to the drop height above the surface and released.
"""
import sys
import time

import numpy as np
import torch

import sphinxsys as sph

dp, drop, output = float(sys.argv[1]), float(sys.argv[2]), sys.argv[3]
max_speed = float(sys.argv[4]) if len(sys.argv) > 4 else 3.0  # m/s, the speed of sound is 10 times of it
width = float(sys.argv[5]) if len(sys.argv) > 5 else 2.4
duration = float(sys.argv[6]) if len(sys.argv) > 6 else 4.2

radius, mass, density, depth, gravity = 0.15, 7.056, 998.2, 0.9, 9.82
wall = 4 * dp
start_height = dp * round((depth + drop) / dp)  # on the lattice
center = np.array([width / 2, width / 2, start_height])
size = np.array([width, width, depth + 0.4])

scene = sph.Scene(-wall * np.ones(3), size + (wall, wall, 0), dp, gravity=(0, 0, -gravity))
scene.set_fluid(sph.box((0, 0, 0), (width, width, depth)), density=density, max_speed=max_speed, viscosity=1.0e-3)
scene.add_solid("tank", sph.box(-wall * np.ones(3), size + (wall, wall, 0)) - sph.box((0, 0, 0), size + (0, 0, dp)))
scene.add_solid("sphere", sph.sphere(center, radius), moving=True, center=center, density=density / 2, max_force=1.0e4, max_torque=1.0e3)
simulation = scene.build()
index = simulation.solid_names.index("sphere")
volume = simulation.masses.numpy()[0, index] / (density / 2)
simulation.set_mass("sphere", mass)


def get_center():
    return center + simulation.translations.numpy()[0, index]


def surface():
    """The volume of the liquid divided by its area, in a strip with a distance to the walls and the sphere."""
    position = torch.from_dlpack(simulation.fluid["Position"]) - torch.from_dlpack(simulation.origins)[0]
    lower, upper = 5 * dp, dp * round(0.2 * width / dp)
    side = dp * round(0.1 * width / dp)
    inside = ((position[:, 0] > lower) & (position[:, 0] < upper) & (position[:, 1] > side) & (position[:, 1] < width - side))
    total = torch.from_dlpack(simulation.fluid["VolumetricMeasure"])[inside].double().sum().item()
    return total / ((upper - lower) * (width - 2 * side))


def settle(steps):
    """The water is not compressed at the start and would oscillate, because there is nearly no dissipation."""
    for _ in range(steps):
        simulation.step(0.005)
        torch.from_dlpack(simulation.fluid["Velocity"]).mul_(0.8)
        levels.append(surface())


def speed():
    """Root mean square of the velocity of the water"""
    return torch.from_dlpack(simulation.fluid["Velocity"]).square().sum(1).mean().sqrt().item()


clock = time.time()
levels = []
settle(300)
level = np.mean(levels[-50:])
distance = level + drop - get_center()[2]
simulation.set_velocity("sphere", (0, 0, distance / 0.3))
settle(60)
simulation.set_velocity("sphere")
settle(100)
speeds = [speed()]
for step in range(20):
    simulation.step(0.01)
    levels.append(surface())
speeds.append(speed())
level = np.mean(levels[-20:])
print(f"volume of the sphere {volume / (4 / 3 * np.pi * radius ** 3):.4f} of the exact one, level {level:.5f} m, "
      f"range in the last 0.2 s {np.ptp(levels[-20:]) * 1000:.2f} mm, speed of the water {speeds} m/s, drop height {get_center()[2] - level:.5f} m, "
      f"force on the held sphere {simulation.forces.numpy()[0, index]} N")

simulation.set_drive_limits("sphere", 0.0, 0.0)
released = simulation.time
times, heights, drift = [0.0], [get_center()[2] - level], 0.0
while simulation.time - released < duration:
    simulation.step(0.005)
    times.append(simulation.time - released)
    position = get_center()
    heights.append(position[2] - level)
    drift = max(drift, np.linalg.norm(position[:2] - center[:2]))
np.savez(output, time=np.array(times), height=np.array(heights), spacing=dp, drop=drop, level=np.array(levels))
print(f"spacing {dp}, drop {drop}: {simulation.fluid.particles_per_env} particles, {simulation.acoustic_steps} steps in "
      f"{time.time() - clock:.0f} s, horizontal drift {drift * 1000:.1f} mm, final height {np.mean(heights[-50:]) * 1000:.2f} mm, "
      f"final speed of the water {speed():.4f} m/s")
