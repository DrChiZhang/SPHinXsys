"""Added mass and damping of a sphere which oscillates vertically, compared with potential flow.

usage: PYTHONPATH=<build folder>/python python forced_heave.py <spacing in m> <floating or submerged> [depth of the water in m]

Both coefficients are divided by the mass of the displaced water, the damping also by the angular frequency. The reference for the
floating sphere, of which half is in the water, is that of Hulme, J. Fluid Mech. 121 (1982) 443, for deep water. A submerged
sphere has the added mass 0.5 and no damping if the walls and the surface are far away. Its center is 0.45 m above the ground, so that
a larger depth increases the pressure around it.
"""
import sys

import numpy as np
import torch

import hyle

spacing, kind = float(sys.argv[1]), sys.argv[2]
depth = float(sys.argv[3]) if len(sys.argv) > 3 else 0.9
floating = {"floating": True, "submerged": False}[kind]
radius, density, gravity = 0.15, 998.2, 9.82
frequency, amplitude, cycles, interval = 8.27, 0.03, 3, 0.0025  # close to the natural frequency of the floating sphere
width = 2.4 if floating else 1.2  # the waves return from the walls after about 3.5 s
reference = (0.422, 0.239) if floating else (0.5, 0.0)

wall = 4 * spacing
surface = spacing * round(depth / spacing)
center = np.array([width / 2, width / 2, surface if floating else spacing * round(0.45 / spacing)])
size = np.array([width, width, depth + 0.4])
scene = hyle.Scene(-wall * np.ones(3), size + (wall, wall, 0), spacing, gravity=(0, 0, -gravity), forces=True)
scene.set_fluid(hyle.box((0, 0, 0), (width, width, surface)), density=density, max_speed=3.0 * max(1.0, depth / 0.9) ** 0.5, viscosity=1.0e-3)
scene.add_solid("tank", hyle.box(-wall * np.ones(3), size + (wall, wall, 0)) - hyle.box((0, 0, 0), size + (0, 0, spacing)))
scene.add_solid("sphere", hyle.sphere(center, radius), moving=True, center=center)
simulation = scene.build()
index = simulation.solid_names.index("sphere")


def force():
    return simulation.forces.numpy()[0, index, 2]


for _ in range(240):  # the water is not compressed at the start and would oscillate
    simulation.step(0.005)
    torch.from_dlpack(simulation.fluid["Velocity"]).mul_(0.8)
held = []
for _ in range(20):
    simulation.step(0.005)
    held.append(force())

displaced = 2 / 3 * np.pi * radius ** 3 * density * (1 if floating else 2)
print(f"{kind}, spacing {spacing}, depth {depth}: force on the held sphere {np.mean(held) / (displaced * gravity):.3f} of the buoyancy")
period = 2 * np.pi / frequency
ends = np.arange(round(cycles * period / interval) + 1) * interval
height = amplitude * np.sin(frequency * ends)
forces = []
for speed in np.diff(height) / interval:
    simulation.set_velocity("sphere", (0, 0, speed))
    simulation.step(interval)
    forces.append(force())
time = (ends[1:] + ends[:-1]) / 2
height = amplitude * np.sin(frequency * time)
dynamic = np.array(forces)
if floating:  # without the change of the buoyancy
    dynamic += density * gravity * np.pi * (radius ** 2 * height - height ** 3 / 3)
for cycle in range(cycles):
    part = (time >= cycle * period) & (time < (cycle + 1) * period)
    waves = [function(n * frequency * time[part]) for n in (1, 2, 3) for function in (np.sin, np.cos)]
    fit = np.linalg.lstsq(np.stack([np.ones(part.sum())] + waves, axis=1), dynamic[part], rcond=None)[0]
    scale = amplitude * frequency ** 2 * displaced
    print(f"  cycle {cycle + 1}: added mass {fit[1] / scale:.3f} ({reference[0]}), damping {-fit[2] / scale:.3f} ({reference[1]})", flush=True)
