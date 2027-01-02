"""Compare a soft body with exact solutions: compression without friction, rest and sliding on a slope.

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
    slope(resolution)
