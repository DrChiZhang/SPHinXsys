"""Dam break with an obstacle, for comparison with the experiment of MARIN (SPHERIC test case 2,
https://www.spheric-sph.org/tests/test-02; Kleefsman et al., J. Comput. Phys. 206, 2005).

usage: python dambreak_obstacle.py <spacing in m> <output.npz> [maximum speed] [viscosity] [duration]

Writes the water heights H1 to H4 and the pressures P1 to P8 of the experiment every 2 ms.
"""
import sys
import time

import numpy as np
import torch

import sphinxsys as sph

dp, output = float(sys.argv[1]), sys.argv[2]
max_speed = float(sys.argv[3]) if len(sys.argv) > 3 else 4.0  # m/s, the speed of sound is 10 times of it
viscosity = float(sys.argv[4]) if len(sys.argv) > 4 else 1.0e-3
duration = float(sys.argv[5]) if len(sys.argv) > 5 else 6.0

size = np.array([3.22, 1.0, 1.0])  # m, the water is at x = 0
wall = 4 * dp
front, back = 2.3955, 2.5565  # m, of the obstacle
# H1 is the closest one to the water, as in the data of the experiment: the water reaches it first.
# The figure of the description has H1 and H3 the other way around.
heights = torch.tensor([[3.22 - x, 0.5] for x in (1.488, 0.992, 0.496, 2.638)])
levels = (0.021, 0.061, 0.101, 0.141)
sensors = torch.tensor([[front, 0.471, z] for z in levels] + [[front + x, 0.471, 0.161] for x in levels])
normals = torch.tensor([[-1.0, 0.0, 0.0]] * 4 + [[0.0, 0.0, 1.0]] * 4)

scene = sph.Scene(-wall * np.ones(3), size + (wall, wall, 0.5), dp)
scene.set_fluid(sph.box((0, 0, 0), (1.228, 1.0, 0.55)), max_speed=max_speed, viscosity=viscosity)
scene.add_solid("tank", sph.box(-wall * np.ones(3), size + (wall, wall, 0)) - sph.box((0, 0, 0), size + (0, 0, dp)))
scene.add_solid("obstacle", sph.box((front, 0.295, 0), (back, 0.698, 0.161)))
scene.add_outlet((-wall, -wall, 1.4), size + (wall, wall, 0.5))  # above the open roof
simulation = scene.build()


def observe():
    """The height is the length of the probe in the water, i.e. without air below the surface. The pressure is the
    average of the liquid in front of the sensor, and zero if there is none."""
    position = torch.from_dlpack(simulation.fluid["Position"]) - torch.from_dlpack(simulation.origins)[0]
    pressure = torch.from_dlpack(simulation.fluid["Pressure"])
    width = 2 * dp * round(max(2 * dp, 0.015) / dp)  # a multiple of the spacing, so that the initial lattice gives the exact height
    device, dtype = position.device, position.dtype
    distance = (position[:, None, :2] - heights.to(device, dtype)).abs().amax(2)
    height = (distance < width / 2).sum(0) * dp ** 3 / width ** 2
    offset = position[:, None] - sensors.to(device, dtype)
    weight = torch.exp(-offset.square().sum(2) / dp ** 2) * ((offset * normals.to(device, dtype)).sum(2) > 0)
    weight = weight * (offset.square().sum(2) < (2.5 * dp) ** 2)
    total = weight.sum(0)
    p = torch.where(total > 0.2, (weight * pressure[:, None]).sum(0) / total.clamp(min=1e-6), 0.0)
    return torch.cat((height, p)).cpu().numpy()


interval = 0.002
times, values = [0.0], [observe()]
start = time.time()
while simulation.time < duration - 0.5 * interval:
    simulation.step(interval)
    times.append(simulation.time)
    values.append(observe())
values = np.array(values)
np.savez(output, time=np.array(times), height=values[:, :4], pressure=values[:, 4:], spacing=dp)
print(f"spacing {dp}: {simulation.fluid.particles_per_env} particles, {simulation.fluid.active_per_env()[0]} at the end, "
      f"{simulation.acoustic_steps} steps in {time.time() - start:.0f} s")
