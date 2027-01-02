"""A soft body in contact with water, compared with exact solutions: floating cubes, and a layer loaded by the water above it.

usage: PYTHONPATH=<build folder>/python python soft_in_liquid.py [particles for the height of the soft body]
"""
import sys

import numpy as np

import hyle

GRAVITY, WATER = 9.81, 1000.0


def tank(size, height, wall):
    half = size / 2
    return hyle.box((-half - wall, -half - wall, -wall), (half + wall, half + wall, height)) - hyle.box((-half, -half, 0), (half, half, 2 * height))


def settle(simulation, duration, measure, interval=0.02):
    """The mean and the scatter of a value in the last part of the time"""
    values = []
    for _ in range(round(duration / interval)):
        simulation.step(interval)
        values.append(measure())
    last = values[len(values) * 2 // 3:]
    return np.mean(last, axis=0), np.std(last, axis=0)


def floating(resolution, density, side=0.04, size=0.12, depth=0.08):
    """The part of the height which is below the surface of the water, and the exact one"""
    dx = side / resolution
    wall, half = 4 * dx, side / 2
    scene = hyle.Scene((-size / 2 - wall, -size / 2 - wall, -wall), (size / 2 + wall, size / 2 + wall, 0.16), dx)
    scene.set_fluid(hyle.box((-size / 2, -size / 2, 0), (size / 2, size / 2, depth)), WATER, max_speed=1.0)
    bottom = round((depth - 0.5 * side) / dx) * dx  # begins with half of it in the water
    scene.set_soft(hyle.box((-half, -half, bottom), (half, half, bottom + side)), 3.0e4, density, 0.45, friction=0.0)
    scene.add_solid("tank", tank(size, 0.16, wall))
    simulation = scene.build()
    volume = simulation.fluid.particles_per_env * dx ** 3

    def draft():
        # the volume of the water gives the level, and the mean height that of the cube
        center = float(simulation.soft.ordered("Position").numpy()[0, :, 2].mean())
        return (volume / size ** 2 - (center - half)) / side / (1 - (side / size) ** 2)  # level = (volume + draft * side^3) / size^2

    mean, scatter = settle(simulation, 3.0, draft)
    return mean, scatter, density / WATER


def loaded_layer(resolution, height=0.04, size=0.08, depth=0.08, modulus=2.0e4, poisson=0.45):
    """Displacement of the surface of a layer between walls without friction by its weight and by the water above it, and the exact one"""
    dx = height / resolution
    wall = 4 * dx
    scene = hyle.Scene((-size / 2 - wall, -size / 2 - wall, -wall), (size / 2 + wall, size / 2 + wall, 0.16), dx)
    scene.set_soft(hyle.box((-size / 2, -size / 2, 0), (size / 2, size / 2, height)), modulus, WATER, poisson, friction=0.0)
    scene.set_fluid(hyle.box((-size / 2, -size / 2, height), (size / 2, size / 2, height + depth)), WATER, max_speed=1.0)
    scene.add_solid("tank", tank(size, 0.16, wall))
    simulation = scene.build()
    start = simulation.soft.ordered("Position").numpy()[0]
    surface = start[:, 2] > height - dx

    def displacement():
        return float((start - simulation.soft.ordered("Position").numpy()[0])[surface, 2].mean())

    mean, scatter = settle(simulation, 1.5, displacement)
    stiffness = modulus * (1 - poisson) / ((1 + poisson) * (1 - 2 * poisson))  # for uniaxial strain
    z = height - dx / 2  # of the particles at the surface
    return mean, scatter, WATER * GRAVITY * (depth * z + height * z - z ** 2 / 2) / stiffness


if __name__ == "__main__":
    resolution = int(sys.argv[1]) if len(sys.argv) > 1 else 10
    print("floating cube: density / that of water, submerged part of the height, its scatter")
    for density in (300.0, 500.0, 800.0):
        draft, scatter, exact = floating(resolution, density)
        print(f"  {exact:.2f} {draft:6.3f} {scatter:6.3f}", flush=True)
    value, scatter, exact = loaded_layer(resolution)
    print(f"layer below water: displacement of the surface {1000 * value:.3f} mm, scatter {1000 * scatter:.3f} mm, exact {1000 * exact:.3f} mm", flush=True)
