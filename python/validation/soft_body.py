"""Compare a soft body with exact solutions: compression without friction, indentation by a sphere,
rest and sliding on a slope.

usage: PYTHONPATH=<build folder>/python python soft_body.py [spacings for the height of the body]
"""
import sys

import numpy as np

import hyle

G = 9.81
SIZE = 0.04  # m, a cube
MODULUS, POISSON, DENSITY = 5.0e4, 0.45, 1000.0


def exact_force(stretch):
    """Compression between plates without friction, for the Neo-Hookean material of the simulation"""
    bulk, shear = MODULUS / 3 / (1 - 2 * POISSON), MODULUS / 2 / (1 + POISSON)

    def stresses(lateral):  # Kirchhoff
        volume = stretch * lateral**2
        scale = volume ** (-2 / 3)
        mean = (stretch**2 + 2 * lateral**2) / 3
        pressure = bulk / 2 * (volume**2 - 1)
        return pressure + shear * scale * (stretch**2 - mean), pressure + shear * scale * (lateral**2 - mean)

    lower, upper = 1.0, 2.0
    for _ in range(60):  # the lateral stress is zero
        middle = (lower + upper) / 2
        lower, upper = (middle, upper) if stresses(middle)[1] < 0 else (lower, middle)
    return -stresses(lower)[0] / stretch * SIZE**2


def compression(spacings):
    dx, wall = SIZE / spacings, 4 * SIZE / spacings
    half, side = SIZE / 2, SIZE
    scene = hyle.Scene((-side, -side, -wall), (side, side, SIZE + wall), dx, gravity=(0, 0, 0), friction=0)
    scene.add_solid("floor", hyle.box((-side, -side, -wall), (side, side, 0)))
    scene.add_solid("plate", hyle.box((-side, -side, SIZE), (side, side, SIZE + wall)), moving=True)
    scene.set_soft(hyle.box((-half, -half, 0), (half, half, SIZE)), MODULUS, DENSITY, POISSON, friction=0)
    simulation = scene.build()
    print("compression: stretch, force on plate and floor / exact force")
    speed = 0.04
    for strain in (0.05, 0.1, 0.2, 0.3):
        simulation.set_velocity("plate", (0, 0, -speed))
        simulation.step(strain * SIZE / speed - simulation.time if strain == 0.05 else (strain - last) * SIZE / speed)
        last = strain
        simulation.set_velocity("plate", (0, 0, 0))
        saved = simulation.save_state()
        simulation.step(0.1)
        simulation.step(0.05)
        force = simulation.soft_forces.numpy()[0, :, 2]
        height = np.ptp(simulation.soft.ordered("Position").numpy()[0, :, 2]) + dx * (1 - strain)
        print(f"  {1 - strain:.2f} {force[1] / exact_force(1 - strain):6.3f} {-force[0] / exact_force(1 - strain):6.3f}"
              f"   height / distance of the plates {height / (SIZE * (1 - strain)):.3f}", flush=True)
        simulation.reset(state=saved)


def indentation(spacings):
    """A pad bonded to the floor, pressed by a sphere without friction. The equation for a finite thickness is that of
    Dimitriadis et al., Biophysical Journal 82 (2002) 2798, for small strains."""
    height, radius, half = 0.03, 0.015, 0.045
    dx = height / spacings
    scene = hyle.Scene((-half, -half, -4 * dx), (half, half, height + 3 * radius), dx, gravity=(0, 0, 0))
    scene.add_solid("floor", hyle.box((-half, -half, -4 * dx), (half, half, 0)))
    scene.add_solid("sphere", hyle.sphere((0, 0, height + radius), radius), moving=True)
    size = 0.9 * half
    scene.set_soft(hyle.box((-size, -size, 0), (size, size, height)), MODULUS, DENSITY, POISSON, friction=0,
                   fixed=hyle.box((-size, -size, 0), (size, size, dx)))
    simulation = scene.build()
    a = -(1.2876 - 1.4678 * POISSON + 1.3442 * POISSON**2) / (1 - POISSON)
    b = (0.6387 - 1.0277 * POISSON + 1.5164 * POISSON**2) / (1 - POISSON)
    print("indentation by a sphere: depth / thickness, force (N), force / that of the equation")
    for depth in (0.001, 0.002, 0.003, 0.004):
        simulation.set_velocity("sphere", (0, 0, -0.01))
        simulation.step(0.1)
        simulation.set_velocity("sphere", (0, 0, 0))
        simulation.step(0.05)
        simulation.step(0.02)
        x = np.sqrt(radius * depth) / height
        factor = (1 - 2 * a * x / np.pi + 4 * a**2 * x**2 / np.pi**2 - 8 / np.pi**3 * (a**3 + 4 * np.pi**2 * b / 15) * x**3
                  + 16 * a / np.pi**4 * (a**3 + 3 * np.pi**2 * b / 5) * x**4)
        exact = 4 / 3 * MODULUS / (1 - POISSON**2) * np.sqrt(radius) * depth**1.5 * factor
        force = simulation.soft_forces.numpy()[0, 1, 2]
        print(f"  {depth / height:.3f} {force:.3f} {force / exact:.3f}", flush=True)


def slope(spacings, friction=0.5):
    angles = np.radians([0, 20, 25, 30, 35, 45])
    dx, wall = SIZE / spacings, 4 * SIZE / spacings
    scene = hyle.Scene((-SIZE, -SIZE, -wall), (5 * SIZE, SIZE, 2 * SIZE), dx, num_envs=len(angles))
    scene.add_solid("floor", hyle.box((-SIZE, -SIZE, -wall), (5 * SIZE, SIZE, 0)))
    scene.set_soft(hyle.box((-SIZE / 2, -SIZE / 2, 0), (SIZE / 2, SIZE / 2, SIZE)), MODULUS, DENSITY, POISSON, friction=friction)
    simulation = scene.build()
    for env, angle in enumerate(angles):
        simulation.set_gravity((G * np.sin(angle), 0, -G * np.cos(angle)), env)
    print(f"slope, friction {friction}: angle, acceleration and exact one (m/s2), speed at the end (mm/s), force / weight")
    simulation.step(0.15)
    start = simulation.soft.ordered("Velocity").numpy()[:, :, 0].mean(axis=1)
    simulation.step(0.15)
    end = simulation.soft.ordered("Velocity").numpy()[:, :, 0].mean(axis=1)
    force = -simulation.soft_forces.numpy()[:, 0, 2] / (DENSITY * SIZE**3 * G * np.cos(angles))
    for k, angle in enumerate(angles):
        exact = max(0, G * (np.sin(angle) - friction * np.cos(angle)))
        print(f"  {np.degrees(angle):3.0f} {(end - start)[k] / 0.15:6.3f} {exact:6.3f} {1000 * end[k]:8.3f} {force[k]:6.3f}")


if __name__ == "__main__":
    resolution = int(sys.argv[1]) if len(sys.argv) > 1 else 20
    compression(resolution)
    indentation(resolution)
    slope(resolution)
