"""Collapse of a cylindrical column of dry granular material on a rough horizontal plane, compared with laws found in experiments.

usage: PYTHONPATH=<build folder>/python python granular_collapse.py [aspect ratio] [spacings in the radius] [friction angle]

With the initial radius r, height h and aspect ratio a = h / r:
- Increase of the radius / r: 1.24 a for a < 1.7 and 1.6 a^0.5 for larger ones, for all materials.
  G. Lube, H. E. Huppert, R. S. J. Sparks, M. A. Hallworth, J. Fluid Mech. 508 (2004) 175-199.
- Final height / r: a for a < tan(friction angle), and tan(friction angle) a^0.09 for larger ones.
  J. M. Warnett, P. Denissenko, P. J. Thomas, E. Kiraci, M. A. Williams, Granular Matter 16 (2014) 115-124,
  whose material has an angle of 39 degrees.
"""
import sys
import time

import numpy as np

import hyle

aspect = float(sys.argv[1]) if len(sys.argv) > 1 else 1.0
resolution = int(sys.argv[2]) if len(sys.argv) > 2 else 20
angle = float(sys.argv[3]) if len(sys.argv) > 3 else 30.0

radius = 0.1  # m
height, dp = aspect * radius, radius / resolution
expected_increase = 1.24 * aspect if aspect < 1.7 else 1.6 * aspect ** 0.5
slope = np.tan(np.radians(angle))
expected_height = aspect if aspect < slope else slope * aspect ** 0.09
size, wall = radius * (1 + 1.5 * expected_increase), 4 * dp
scene = hyle.Scene(lower=(-size, -size, -wall), upper=(size, size, height + 4 * dp), spacing=dp)
scene.set_granular(hyle.cylinder((0, 0, 0), (0, 0, height), radius), friction_angle=angle, max_speed=np.sqrt(2 * 9.81 * height))
scene.add_solid("floor", hyle.box((-size, -size, -wall), (size, size, 0)))
simulation = scene.build()

clock = time.time()
simulation.step(6.0 * np.sqrt(height / 9.81))  # the experiments give 3 for the duration of the spreading
position = simulation.granular.ordered("Position").numpy()[0]
distance = np.hypot(position[:, 0], position[:, 1])
# the edge is where the average height becomes less than half a layer of particles
edges = np.arange(0.0, size, dp)
heights = np.histogram(distance, edges)[0] * dp ** 3 / (np.pi * np.diff(edges ** 2))
increase = edges[1:][heights > 0.5 * dp].max() / radius - 1
# of the particles around the axis, whose centers are half a spacing below the surface
final_height = (np.sort(position[distance < 2 * dp, 2])[-4:].mean() + 0.5 * dp) / radius
print(f"aspect ratio {aspect:g}, {resolution} spacings in the radius, {len(position)} particles, friction angle {angle:g} degrees: "
      f"radius increased by {increase:.2f} (experiments {expected_increase:.2f}), "
      f"height {final_height:.2f} (experiments {expected_height:.2f}), {time.time() - clock:.0f} s")
