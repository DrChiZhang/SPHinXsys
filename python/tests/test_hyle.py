import gc
import os
import subprocess
import sys
import tempfile
import unittest

import numpy as np

import hyle

try:
    import torch
except ImportError:
    torch = None

DP = 0.05
WALL = 4 * DP
TOLERANCE = 1.0e-4 if hyle.uses_gpu else 1.0e-9  # round-off errors, which grow with the flow


def tank(inner):
    inner = np.array(inner)
    return hyle.box(-WALL * np.ones(3), inner + WALL) - hyle.box(np.zeros(3), inner)


def dambreak(num_envs, moving=False, viscosity=0.0):
    size = np.array([0.8, 0.4, 0.8])
    margin = WALL + (0.3 if moving else 0.0)
    scene = hyle.Scene(-margin * np.ones(3), size + margin, DP, num_envs, gravity=(0, 0, -1))
    scene.set_fluid(hyle.box((0, 0, 0), (0.4, 0.4, 0.4)), density=1.0, max_speed=2.0, viscosity=viscosity)
    scene.add_solid("tank", tank(size), moving=moving)
    return scene.build()


class Shapes(unittest.TestCase):
    def test_contains(self):
        shape = hyle.box((0, 0, 0), (1, 1, 1)) - hyle.sphere((0.5, 0.5, 0.5), 0.2) + hyle.cylinder((2, 0, 0), (2, 0, 3), 0.5)
        gc.collect()  # the parts are kept by the combination
        self.assertTrue(shape.contains((0.1, 0.1, 0.1)))
        self.assertFalse(shape.contains((0.5, 0.5, 0.6)))
        self.assertTrue(shape.contains((2.3, 0.3, 2.9)))
        self.assertFalse(shape.contains((2.3, 0.3, 3.1)))
        lower, upper = shape.bounds
        np.testing.assert_allclose(upper, (2.5, 1, 3), atol=1e-5)
        lower, upper = (hyle.box((0, 0, 0), (1, 1, 1)) - hyle.box((0.2, 0.2, 0.2), (0.8, 0.8, 2))).bounds
        np.testing.assert_allclose(upper, (1, 1, 1), atol=1e-6)

    def test_errors(self):
        with self.assertRaisesRegex(hyle.Error, "positive"):
            hyle.box((0, 0, 0), (1, 0, 1))
        with self.assertRaisesRegex(hyle.Error, "no file"):
            hyle.mesh("missing.stl")
        scene = hyle.Scene((0, 0, 0), (1, 1, 1), DP)
        with self.assertRaisesRegex(hyle.Error, "no fluid"):
            scene.build()
        scene.set_fluid(hyle.box((0, 0, 0), (0.4, 0.4, 0.4)))
        with self.assertRaisesRegex(hyle.Error, "no solid"):
            scene.build()
        scene.add_solid("tank", tank((1, 1, 1)))
        with self.assertRaisesRegex(hyle.Error, "inside of the bounds"):
            scene.build()


class Simulation(unittest.TestCase):
    def test_same_as_single_simulation(self):
        single, many = dambreak(1), dambreak(5)
        initial = many.fluid.ordered("Position").numpy()
        self.assertEqual(initial.shape, (5, 512, 3))
        for _ in range(5):
            single.step(0.1)
            many.step(0.1)
        self.assertAlmostEqual(many.time, 0.5, places=6)
        self.assertEqual(single.acoustic_steps, many.acoustic_steps)
        position = many.fluid.ordered("Position").numpy()
        self.assertGreater(np.abs(position - initial).max(), 0.1)
        reference = np.broadcast_to(single.fluid.ordered("Position").numpy(), position.shape)
        np.testing.assert_allclose(position, reference, atol=TOLERANCE)
        np.testing.assert_allclose(many.average_positions(), position.mean(axis=1), atol=1e-5)
        np.testing.assert_allclose(many.energies(), np.full(5, single.energies()[0]), atol=TOLERANCE)
        speed = np.linalg.norm(many.fluid.ordered("Velocity").numpy(), axis=2).max(axis=1)
        np.testing.assert_allclose(many.maximum_speeds(), speed, rtol=1e-5)
        self.assertLess(many.energies()[0], dambreak(1).energies()[0])

    def test_cup(self):
        cup = hyle.cylinder((0, 0, -WALL), (0, 0, 0.6), 0.3 + WALL) - hyle.cylinder((0, 0, 0), (0, 0, 0.7), 0.3)
        scene = hyle.Scene((-0.8, -0.8, -0.8), (0.8, 0.8, 0.8), DP, 2, gravity=(0, 0, -1))
        scene.set_fluid(hyle.cylinder((0, 0, 0), (0, 0, 0.3), 0.3), density=1.0, max_speed=1.5)
        scene.add_solid("cup", cup, moving=True, center=(0, 0, 0))
        simulation = scene.build()
        simulation.set_velocity("cup", angular_velocity=[[0, 0, 0], [0, 2, 0]])
        simulation.step(1.0)
        position = simulation.fluid.ordered("Position").numpy()
        in_cup = (np.linalg.norm(position[0, :, :2], axis=1) < 0.3) & (position[0, :, 2] > 0) & (position[0, :, 2] < 0.45)
        self.assertTrue(in_cup.all())  # the cup at rest
        self.assertLess(position[1, :, 2].min(), -0.2)  # the turned one

    def test_data_of_particles(self):
        simulation = dambreak(3)
        self.assertEqual(simulation.fluid.particles_per_env, 512)
        self.assertIn("Pressure", simulation.fluid.names)
        simulation.step(0.5)  # the particles are sorted after 100 advection steps
        while simulation.advection_steps < 101:
            simulation.step(0.5)
        env = simulation.fluid["EnvironmentID"].numpy()
        local = simulation.fluid["Position"].numpy() - simulation.origins.numpy()[env]
        ordered = simulation.fluid.ordered("Position").numpy()
        original = simulation.fluid["OriginalID"].numpy()
        self.assertFalse(np.array_equal(original, np.sort(original)))
        for k in range(3):
            np.testing.assert_allclose(np.sort(local[env == k], axis=0), np.sort(ordered[k], axis=0), atol=1e-6)
        with self.assertRaisesRegex(hyle.Error, "no variable 'Unknown'"):
            simulation.fluid["Unknown"]

    def test_reset_and_states(self):
        simulation = dambreak(4)
        simulation.step(0.2)
        middle = simulation.save_state()
        reference = simulation.fluid.ordered("Position").numpy()
        energies = simulation.energies()
        simulation.step(0.2)
        later = simulation.fluid.ordered("Position").numpy()
        simulation.reset([1, 3])
        np.testing.assert_allclose(simulation.env_times, [0.4, 0, 0.4, 0], atol=1e-6)
        position = simulation.fluid.ordered("Position").numpy()
        np.testing.assert_array_equal(position[[0, 2]], later[[0, 2]])
        self.assertEqual(position[1].min(), position[3].min())
        self.assertGreater(np.abs(position[1] - later[1]).max(), 0.05)
        simulation.reset(np.array([0]), state=middle)
        np.testing.assert_array_equal(simulation.fluid.ordered("Position").numpy()[0], reference[0])
        simulation.reset(state=middle)
        np.testing.assert_allclose(simulation.energies(), energies, rtol=1e-5)
        simulation.reset()
        self.assertEqual(simulation.save_state(middle), middle)
        simulation.step(0.1)
        simulation.reset(2, state=middle)
        self.assertEqual(simulation.env_times[2], 0.0)
        with self.assertRaises(IndexError):
            simulation.reset([4])
        with self.assertRaisesRegex(hyle.Error, "no state 7"):
            simulation.reset([0], state=7)

    def test_gravity(self):
        simulation = dambreak(3)
        simulation.set_gravity((0.5, 0, -1), envs=[1])
        np.testing.assert_allclose(simulation.gravity.numpy(), [[0, 0, -1], [0.5, 0, -1], [0, 0, -1]])
        simulation.step(0.3)
        x = simulation.average_positions()[:, 0]
        self.assertAlmostEqual(x[0], x[2], delta=TOLERANCE)
        self.assertGreater(x[1], x[0] + 0.01)
        simulation.reset([1])
        np.testing.assert_allclose(simulation.gravity.numpy()[1], [0, 0, -1])

    def test_liquid_at_rest_in_moving_tank(self):
        """The tank moves with constant velocity and the liquid with it after some time."""
        simulation = dambreak(2, moving=True, viscosity=0.05)
        simulation.set_velocity("tank", velocity=(0.1, 0, 0), envs=[1])
        simulation.step(2.0)
        translation = simulation.translations.numpy()
        np.testing.assert_allclose(translation[:, 0], [[0, 0, 0], [0.2, 0, 0]], atol=1e-4)
        wall = simulation.solids.ordered("Position").numpy()
        np.testing.assert_allclose(wall[1] - wall[0], np.broadcast_to((0.2, 0, 0), wall[0].shape), atol=1e-4)
        velocity = simulation.fluid.ordered("Velocity").numpy().mean(axis=1)
        self.assertAlmostEqual(velocity[1, 0] - velocity[0, 0], 0.1, delta=0.05)
        position = simulation.fluid.ordered("Position").numpy()
        self.assertGreater(position[1, :, 0].min(), 0.2)
        self.assertLess(position[1, :, 0].max(), 1.0)

    def test_rotation(self):
        simulation = dambreak(2, moving=True)
        simulation.set_velocity("tank", angular_velocity=(0, 0.5, 0), envs=1)
        before = simulation.solids.ordered("Position").numpy()[1]
        simulation.step(0.4)
        c, s = np.cos(0.2), np.sin(0.2)
        rotation = np.array([[c, 0, s], [0, 1, 0], [-s, 0, c]])
        np.testing.assert_allclose(simulation.rotations.numpy()[1, 0], rotation, atol=1e-5)
        center = np.array([0.4, 0.2, 0.4])
        after = simulation.solids.ordered("Position").numpy()[1]
        np.testing.assert_allclose(after, (before - center) @ rotation.T + center, atol=1e-5)
        # a pose can be given directly
        simulation.rotations.assign(np.eye(3))
        simulation.set_velocity("tank")
        simulation.step(1.0e-4)
        np.testing.assert_allclose(simulation.solids.ordered("Position").numpy()[1], before, atol=1e-5)

    def test_solids(self):
        scene = hyle.Scene(-WALL * np.ones(3), (1 + WALL,) * 3, DP, num_envs=2)
        scene.set_fluid(hyle.box((0, 0, 0), (1, 1, 0.3)))
        scene.add_solid("tank", tank((1, 1, 1)))
        scene.add_solid("block", hyle.box((0.4, 0.4, 0), (0.6, 0.6, 0.6)), moving=True)
        simulation = scene.build()
        self.assertEqual(simulation.solid_names, ["tank", "block"])
        self.assertEqual(simulation.fluid.particles_per_env, (20 * 20 - 16) * 6)  # without the block
        with self.assertRaisesRegex(hyle.Error, "moving=True"):
            simulation.set_velocity("tank", (1, 0, 0))
        solid = simulation.solids.ordered("ComponentID").numpy()[0]
        position = simulation.solids.ordered("Position").numpy()
        normal = simulation.solids.ordered("NormalDirection").numpy()[0]
        bottom = (solid == 1) & (position[0, :, 2] < 0.06)  # touches the tank
        center = bottom & (np.abs(position[0, :, :2] - 0.5).max(axis=1) < 0.05)
        np.testing.assert_allclose(normal[center], np.broadcast_to((0, 0, -1), normal[center].shape), atol=1e-5)
        simulation.set_velocity("block", (0, 0, 0.5))
        simulation.step(0.1)
        moved = simulation.solids.ordered("Position").numpy() - position
        np.testing.assert_allclose(moved[:, solid == 1], np.broadcast_to((0, 0, 0.05), moved[:, solid == 1].shape), atol=1e-5)
        self.assertLess(np.abs(moved[:, solid == 0]).max(), 1e-6)

    def test_forces(self):
        scene = hyle.Scene(-WALL * np.ones(3), (1 + WALL,) * 3, DP, num_envs=2, gravity=(0, 0, -1), forces=True)
        scene.set_fluid(hyle.box((0, 0, 0), (1, 1, 0.5)), density=1.0, max_speed=1.5, viscosity=0.01)
        scene.add_solid("tank", tank((1, 1, 1)))
        scene.add_solid("block", hyle.box((0.3, 0.3, 0.15), (0.7, 0.7, 0.35)), moving=True)
        simulation = scene.build()
        gravity = np.array([[0, 0, -1], [0.3, 0, -1]])
        simulation.set_gravity(gravity)
        simulation.set_velocity("block", angular_velocity=(0, 0.3, 0))
        particle_mass = DP**3
        mass = simulation.fluid.particles_per_env * particle_mass

        def momentum():
            return simulation.fluid.ordered("Velocity").numpy().astype(float).sum(axis=1) * particle_mass

        for _ in range(4):
            before = momentum()
            simulation.step(0.25)
            change = (momentum() - before) / 0.25
            np.testing.assert_allclose(simulation.forces.numpy().sum(axis=1), mass * gravity - change, atol=5e-5)
        force = simulation.forces.numpy()
        self.assertAlmostEqual(force[0, 1, 2], 0.4 * 0.4 * 0.2, delta=0.006)  # buoyancy
        self.assertGreater(force[1, :, 0].sum(), 0.05)

        # from the forces of the particles, in a single time step
        steps = simulation.acoustic_steps
        simulation.step(1.0e-4)
        self.assertEqual(simulation.acoustic_steps, steps + 1)
        particle_force = sum(simulation.solids.ordered(name + "ForceFromFluid").numpy() for name in ("Pressure", "Viscous"))
        solid = simulation.solids.ordered("ComponentID").numpy()[0] == 1
        arm = simulation.solids.ordered("Position").numpy()[:, solid] - [0.5, 0.5, 0.25]
        np.testing.assert_allclose(simulation.forces.numpy()[:, 1], particle_force[:, solid].sum(axis=1), atol=1e-6)
        np.testing.assert_allclose(simulation.torques.numpy()[:, 1],
                                   np.cross(arm, particle_force[:, solid]).sum(axis=1), atol=1e-6)
        simulation.reset([1])
        self.assertEqual(np.abs(simulation.forces.numpy()[1]).max(), 0.0)
        with self.assertRaisesRegex(hyle.Error, "forces=True"):
            dambreak(1).forces

    def test_pressure_on_thin_wall(self):
        """With a single layer of particles between the water and the air."""
        scene = hyle.Scene(-WALL * np.ones(3), (1 + WALL,) * 3, DP, gravity=(0, 0, -1), forces=True)
        scene.set_fluid(hyle.box((0, 0, 0), (0.5, 1, 0.5)), density=1.0, max_speed=1.5, viscosity=0.01)
        scene.add_solid("tank", tank((1, 1, 1)))
        scene.add_solid("plate", hyle.box((0.5, 0, 0), (0.5 + DP, 1, 1)), moving=True)
        simulation = scene.build()
        simulation.step(1.5)
        simulation.step(2.5)
        self.assertAlmostEqual(simulation.forces.numpy()[0, 1, 0] / (0.5 * 0.5**2), 1, delta=0.1)

    def test_resistance_of_slow_solid(self):
        """It is nearly zero. The pair force, which is the opposite of that on the water, increases with the pressure."""
        scene = hyle.Scene(-WALL * np.ones(3), (1 + WALL,) * 3, DP, gravity=(0, 0, -1), forces=True)
        scene.set_fluid(hyle.box((0, 0, 0), (1, 1, 0.8)), density=1.0, max_speed=1.5, viscosity=0.001)
        scene.add_solid("tank", tank((1, 1, 1)))
        scene.add_solid("block", hyle.box((0.2, 0.35, 0.1), (0.4, 0.65, 0.3)), moving=True)
        simulation = scene.build()
        simulation.step(2.0)
        simulation.set_velocity("block", (0.05, 0, 0))
        simulation.step(1.0)
        block = simulation.solids.ordered("ComponentID").numpy()[0] == 1
        resistance, pair_resistance = [], []
        for _ in range(40):
            simulation.step(0.1)
            resistance.append(-simulation.forces.numpy()[0, 1, 0])
            pair_resistance.append(-sum(simulation.solids.ordered("PressureForce" + name).numpy()[0, block, 0].sum()
                                        for name in ("FromFluid", "Difference")))
        self.assertLess(abs(np.mean(resistance)), 0.4 * np.mean(pair_resistance))

    def test_floating_solid(self):
        scene = hyle.Scene(-WALL * np.ones(3), (1.2 + WALL, 1.2 + WALL, 1 + WALL), DP, num_envs=3, gravity=(0, 0, -1))
        scene.set_fluid(hyle.box((0, 0, 0), (1.2, 1.2, 0.5)), density=1.0, max_speed=1.5, viscosity=0.01)
        scene.add_solid("tank", tank((1.2, 1.2, 1)))
        scene.add_solid("raft", hyle.box((0.4, 0.4, 0.4), (0.8, 0.8, 0.6)), density=0.6)
        simulation = scene.build()
        mass = 0.4 * 0.4 * 0.2 * 0.6
        np.testing.assert_allclose(simulation.masses.numpy(), [[0, mass]] * 3, rtol=1e-5)
        inertia = mass / 12 * np.diag([0.2, 0.2, 0.32])
        np.testing.assert_allclose(simulation.inertias.numpy()[0, 1], inertia, atol=1e-6)
        simulation.set_mass("raft", mass / 2, envs=[1])
        np.testing.assert_allclose(simulation.inertias.numpy()[1, 1], inertia / 2, atol=1e-6)
        angle = np.radians(20)  # the last one is released with an inclination and returns
        rotations = simulation.rotations.numpy()
        rotations[2, 1] = [[np.cos(angle), 0, np.sin(angle)], [0, 1, 0], [-np.sin(angle), 0, np.cos(angle)]]
        simulation.rotations.assign(rotations)
        simulation.step(4.0)
        heights = []
        for _ in range(12):
            simulation.step(0.25)
            heights.append(0.5 + simulation.translations.numpy()[:, 1, 2])
        upright = simulation.rotations.numpy()[:, 1, 2, 2]
        self.assertGreater(upright.min(), np.cos(np.radians(6)))
        volume = simulation.fluid.particles_per_env * DP**3
        draft = np.array([0.12, 0.06, 0.12])
        expected = (volume + 0.16 * draft) / 1.44 - draft + 0.1
        np.testing.assert_allclose(np.mean(heights, axis=0), expected, atol=0.7 * DP)
        self.assertGreater(np.mean(heights, axis=0)[1], np.mean(heights, axis=0)[0] + 0.03)
        np.testing.assert_array_equal(simulation.translations.numpy()[:, 0], 0.0)
        simulation.reset([1])
        np.testing.assert_allclose(simulation.masses.numpy()[:, 1], mass, rtol=1e-5)
        np.testing.assert_allclose(simulation.translations.numpy()[1], 0.0)
        with self.assertRaisesRegex(hyle.Error, "not free"):
            simulation.set_mass("tank", 1.0)
        with self.assertRaisesRegex(hyle.Error, "positive"):
            simulation.set_mass("raft", 0.0)
        with self.assertRaisesRegex(hyle.Error, "is free"):
            scene.add_solid("other", hyle.sphere((0, 0, 0), 1), center=(0, 0, 0), density=1.0)

    def test_contact_of_solids(self):
        scene = hyle.Scene(-WALL * np.ones(3), (2.4 + WALL, 1 + WALL, 1 + WALL), DP, num_envs=3, friction=0.3)
        scene.set_fluid(hyle.box((2.2, 0, 0), (2.4, 1, 0.1)), density=1.0, max_speed=1.5)  # away from the block
        scene.add_solid("tank", tank((2.4, 1, 1)))
        scene.add_solid("block", hyle.box((0.3, 0.3, 0), (0.7, 0.7, 0.3)), density=2.0)
        simulation = scene.build()
        weight = 0.4 * 0.4 * 0.3 * 2.0
        simulation.set_gravity([[0, 0, -1], [0.15, 0, -1], [0.6, 0, -1]])  # the limit of sticking is 0.3
        simulation.step(0.8)
        contact = simulation.contact_forces.numpy()
        np.testing.assert_allclose(contact[:, 1, 2], weight, rtol=0.05)
        np.testing.assert_allclose(contact[:, 1, 0], [0, -0.15 * weight, -0.3 * weight], atol=0.05 * weight)
        np.testing.assert_allclose(contact.sum(axis=1), 0.0, atol=1e-5)
        np.testing.assert_array_equal(simulation.forces.numpy()[:, 1], 0.0)
        translation = simulation.translations.numpy()[:, 1]
        np.testing.assert_allclose(translation[:, 2], 0.0, atol=0.1 * DP)
        np.testing.assert_allclose(translation[:, 0], [0, 0, 0.5 * 0.3 * 0.8**2], atol=0.02)

    def test_collision_of_free_solids(self):
        scene = hyle.Scene(-WALL * np.ones(3), (2 + WALL, 1 + WALL, 1 + WALL), DP, num_envs=2, gravity=(0, 0, 0))
        scene.set_fluid(hyle.box((0, 0, 0), (0.2, 0.2, 0.2)), density=1.0, max_speed=1.5)
        scene.add_solid("tank", tank((2, 1, 1)))
        scene.add_solid("first", hyle.box((0.5, 0.3, 0.4), (0.8, 0.6, 0.7)), density=2.0)
        scene.add_solid("second", hyle.sphere((1.2, 0.5, 0.6), 0.2), density=0.5)
        simulation = scene.build()
        simulation.set_velocity("first", (0.5, 0, 0), envs=[1])
        mass = simulation.masses.numpy()[0, 1:]
        inertia = simulation.inertias.numpy()[0, 1:]
        centers = np.array([[0.65, 0.45, 0.55], [1.2, 0.5, 0.6]])

        def momenta():
            velocity = simulation.velocities.numpy()[:, 1:]
            position = centers + simulation.translations.numpy()[:, 1:]
            rotation = simulation.rotations.numpy()[:, 1:]
            spin = np.einsum("knij,njl,knml,knm->kni", rotation, inertia, rotation, simulation.angular_velocities.numpy()[:, 1:])
            linear = mass[:, None] * velocity
            return linear.sum(axis=1), (spin + np.cross(position, linear)).sum(axis=1)

        before = momenta()
        simulation.step(1.0)
        after = momenta()
        velocity = simulation.velocities.numpy()
        self.assertGreater(velocity[1, 2, 0], velocity[1, 1, 0] + 0.1)  # separated again
        self.assertGreater(np.abs(simulation.angular_velocities.numpy()[1, 1:]).max(), 0.05)
        np.testing.assert_allclose(after[0], before[0], atol=1e-5)
        np.testing.assert_allclose(after[1], before[1], atol=1e-3)
        np.testing.assert_array_equal(velocity[0], 0.0)

    def test_driven_solid_is_stopped(self):
        scene = hyle.Scene(-WALL * np.ones(3), (2 + WALL, 1 + WALL, 1 + WALL), DP, num_envs=3, gravity=(0, 0, -1))
        scene.set_fluid(hyle.box((0, 0, 0), (0.2, 1, 0.1)), density=1.0, max_speed=1.5)  # away from the tool
        scene.add_solid("tank", tank((2, 1, 1)))
        scene.add_solid("tool", hyle.box((1.0, 0.3, 0.4), (1.4, 0.7, 0.7)), moving=True, density=2.0,
                        max_force=0.5, max_torque=0.2, center=(1.0, 0.5, 0.55))
        simulation = scene.build()
        weight = 0.4 * 0.4 * 0.3 * 2.0
        simulation.set_velocity("tool", [[0, 0, 0], [0.5, 0, 0], [0, 0, 0]], [[0, 0, 0], [0, 0, 0], [0, 0, 1.0]])
        simulation.step(0.4)
        translation = simulation.translations.numpy()[:, 1]
        np.testing.assert_allclose(translation[0], 0.0, atol=1e-6)  # the gravity is balanced by the drive
        np.testing.assert_allclose(simulation.drive_forces.numpy()[0, 1], [0, 0, weight], atol=1e-5)
        self.assertAlmostEqual(simulation.velocities.numpy()[1, 1, 0], 0.5, places=5)
        # the given point does not move, although the mass center rotates about it
        angle = np.arcsin(simulation.rotations.numpy()[2, 1, 1, 0])
        center = np.array([1.2, 0.5, 0.55]) + translation[2]
        point = center - 0.2 * np.array([np.cos(angle), np.sin(angle), 0])
        np.testing.assert_allclose(point, [1.0, 0.5, 0.55], atol=5e-3)  # with a delay at the start
        self.assertAlmostEqual(simulation.angular_velocities.numpy()[2, 1, 2], 1.0, places=4)
        simulation.step(1.4)
        simulation.step(0.5)
        translation = simulation.translations.numpy()[1, 1]
        self.assertAlmostEqual(translation[0], 0.6, delta=0.2 * DP)  # at the wall
        drive, contact = simulation.drive_forces.numpy()[1, 1], simulation.contact_forces.numpy()[1, 1]
        self.assertAlmostEqual(np.linalg.norm(drive), 0.5, delta=0.01)
        np.testing.assert_allclose(contact + drive, [0, 0, weight], atol=0.02)
        simulation.reset([1])
        np.testing.assert_allclose(simulation.target_velocities.numpy()[1], 0.0)
        # released in one environment
        simulation.reset()
        simulation.set_drive_limits("tool", 0.0, 0.0, envs=[2])
        simulation.step(0.3)
        height = simulation.translations.numpy()[:, 1, 2]
        np.testing.assert_allclose(height, [0.0, 0.0, -0.5 * 0.3 ** 2], atol=2e-3)
        np.testing.assert_allclose(simulation.drive_forces.numpy()[2, 1], 0.0, atol=1e-6)
        simulation.reset([2])
        self.assertAlmostEqual(simulation.max_forces.numpy()[2, 1], 0.5, places=6)
        with self.assertRaisesRegex(hyle.Error, "not driven"):
            simulation.set_drive_limits("tank", 0.0, 0.0)
        with self.assertRaisesRegex(hyle.Error, "max_force"):
            scene.add_solid("other", hyle.sphere((0, 0, 0), 1), moving=True, density=1.0)
        with self.assertRaisesRegex(hyle.Error, "no joint"):
            simulation.joint_forces

    def test_joints(self):
        scene = hyle.Scene(-WALL * np.ones(3), (2 + WALL, 1 + WALL, 1.4 + WALL), DP, num_envs=2, gravity=(0, 0, -1))
        scene.set_fluid(hyle.box((0, 0, 0), (0.2, 1, 0.1)), density=1.0, max_speed=1.5)
        scene.add_solid("tank", tank((2, 1, 1.4)))
        scene.add_solid("gripper", hyle.box((0.5, 0.4, 1.0), (0.7, 0.6, 1.2)), moving=True)
        scene.add_solid("handle", hyle.box((0.5, 0.4, 0.6), (0.7, 0.6, 1.0)), density=1.0)
        scene.add_solid("blade", hyle.box((0.5, 0.4, 0.4), (0.9, 0.6, 0.6)), density=1.0)
        scene.add_solid("piston", hyle.box((1.3, 0.4, 0.8), (1.5, 0.6, 1.0)), density=1.0)
        self.assertEqual(scene.add_joint("fixed", "handle", "gripper", (0.6, 0.5, 1.0)), 0)
        self.assertEqual(scene.add_joint("hinge", "blade", "handle", (0.6, 0.5, 0.6), (0, 1, 0), damping=0.02), 1)
        scene.add_joint("slider", "piston", None, (1.4, 0.5, 0.9), (0, 0, 1), damping=0.02)
        with self.assertRaisesRegex(hyle.Error, "needs a density"):
            scene.add_joint("ball", "tank", "blade")
        simulation = scene.build()
        masses = simulation.masses.numpy()[0]
        np.testing.assert_allclose(masses, [0, 0, 0.016, 0.016, 0.008], rtol=1e-5)
        simulation.set_velocity("gripper", (0.1, 0, 0), envs=[1])
        simulation.step(0.5)
        # with a terminal velocity m g / damping = 0.4 and a relaxation time of 0.4
        velocity = simulation.velocities.numpy()
        np.testing.assert_allclose(velocity[:, 4], [[0, 0, -0.4 * (1 - np.exp(-0.5 / 0.4))]] * 2, atol=2e-3)
        np.testing.assert_allclose(velocity[1, 2], [0.1, 0, 0], atol=1e-3)
        simulation.step(8.0)
        # the blade swings slowly to the position below the hinge, its mass center is at a distance of 0.1414 from it
        length = np.sqrt(0.02)
        angle = 2 * np.arctan(np.tan(np.pi / 8) * np.exp(-8.5 * 0.016 * length / 0.02))
        translation, rotation = simulation.translations.numpy(), simulation.rotations.numpy()
        np.testing.assert_allclose(translation[0, 2], 0.0, atol=1e-3)
        np.testing.assert_allclose(translation[1, 2] - translation[0, 2], [0.85, 0, 0], atol=2e-3)
        np.testing.assert_allclose(translation[:, 3] - translation[:, 2],
                                   [[length * np.sin(angle) - 0.1, 0, 0.1 - length * np.cos(angle)]] * 2, atol=2e-3)
        np.testing.assert_allclose(rotation[:, 3, 1], [[0, 1, 0]] * 2, atol=1e-4)
        force = simulation.joint_forces.numpy()
        simulation.step(0.5)
        force = simulation.joint_forces.numpy()
        np.testing.assert_allclose(force[:, 0], [[0, 0, 0.032]] * 2, atol=3e-4)
        np.testing.assert_allclose(force[:, 1], [[0, 0, 0.016]] * 2, atol=3e-4)
        # the piston lies on the ground
        np.testing.assert_allclose(simulation.contact_forces.numpy()[:, 4, 2], 0.008, rtol=0.05)
        np.testing.assert_allclose(translation[:, 4], [[0, 0, -0.8]] * 2, atol=0.1 * DP)

    def test_divergence(self):
        undisturbed, simulation = dambreak(3), dambreak(3)
        self.check_divergence(simulation, undisturbed)

    def test_divergence_with_free_solid(self):
        def create():
            scene = hyle.Scene(-WALL * np.ones(3), (0.8 + WALL,) * 3, DP, num_envs=3, gravity=(0, 0, -1))
            scene.set_fluid(hyle.box((0, 0, 0), (0.8, 0.8, 0.4)), density=1.0, max_speed=2.0)
            scene.add_solid("tank", tank((0.8, 0.8, 0.8)))
            scene.add_solid("ball", hyle.sphere((0.4, 0.4, 0.4), 0.15), density=0.5)
            return scene.build()

        self.check_divergence(create(), create())

    def check_divergence(self, simulation, undisturbed):
        for value in (np.nan, 1.0e3):
            env = simulation.fluid["EnvironmentID"].numpy()
            velocity = simulation.fluid["Velocity"].numpy()
            velocity[env == 1] = value
            simulation.fluid["Velocity"].assign(velocity)
            with self.assertRaises(hyle.DivergenceError) as context:
                simulation.step(0.1)
            self.assertEqual(context.exception.environments, [1])
            simulation.reset([1])
            simulation.step(0.1)
            self.assertTrue(np.isfinite(simulation.energies()).all())
            simulation.reset()
        simulation.step(0.1)
        undisturbed.step(0.1)
        np.testing.assert_allclose(simulation.fluid.ordered("Position").numpy(),
                                   undisturbed.fluid.ordered("Position").numpy(), atol=TOLERANCE)

    def test_invalid_duration(self):
        simulation = dambreak(1)
        for duration in (0.0, -1.0, float("nan")):
            with self.assertRaisesRegex(hyle.Error, "duration"):
                simulation.step(duration)

    def test_build_many_times(self):
        """Simulations exist as long as they are used, and the files are only written on request."""
        with tempfile.TemporaryDirectory() as folder:
            code = ("import sys; sys.path.insert(0, sys.argv[1]); import test_hyle as t\n"
                    "for i in range(5): s = t.dambreak(2); s.step(0.05); a = s.fluid['Position']\n"
                    "del s; assert abs(a.numpy()).max() < 10\n"
                    "s = t.dambreak(1)\n")
            run = subprocess.run([sys.executable, "-c", code, os.path.dirname(os.path.abspath(__file__))],
                                 cwd=folder, capture_output=True, text=True)
            self.assertEqual((run.returncode, run.stdout, run.stderr), (0, "", ""))
            self.assertEqual(os.listdir(folder), [])
            simulation = dambreak(1)
            simulation.write_vtp(os.path.join(folder, "output"))
            self.assertTrue(os.listdir(os.path.join(folder, "output")))


@unittest.skipIf(torch is None or (hyle.uses_gpu and not torch.cuda.is_available()), "requires PyTorch")
class SharedMemory(unittest.TestCase):
    def test_shared_with_torch(self):
        simulation = dambreak(3)
        velocity = torch.from_dlpack(simulation.fluid["Velocity"])
        env = torch.from_dlpack(simulation.fluid["EnvironmentID"])
        self.assertEqual(velocity.is_cuda, hyle.uses_gpu)
        self.assertEqual(tuple(velocity.shape), (3 * 512, 3))
        before = velocity.clone()
        simulation.step(0.1)
        self.assertGreater((velocity - before).abs().max().item(), 0.05)  # without calling from_dlpack again
        velocity[env.long() == 2] = 0.0
        np.testing.assert_array_equal(simulation.fluid.ordered("Velocity").numpy()[2], 0.0)
        gravity = torch.from_dlpack(simulation.gravity)
        gravity[:] = torch.tensor([[0.0, 0, 0], [0, 0, -1], [0, 0, 1]])
        simulation.reset([0])
        np.testing.assert_allclose(simulation.gravity.numpy(), [[0, 0, -1], [0, 0, -1], [0, 0, 1]])

    def test_control_with_torch(self):
        simulation = dambreak(2, moving=True)
        velocities = torch.from_dlpack(simulation.velocities)
        self.assertEqual(tuple(velocities.shape), (2, 1, 3))
        velocities[1, 0, 1] = 0.25
        simulation.step(0.2)
        translations = torch.from_dlpack(simulation.translations)
        self.assertAlmostEqual(translations[1, 0, 1].item(), 0.05, places=5)
        simulation.set_velocity("tank", angular_velocity=(0, 0, 1))
        simulation.step(0.1)
        rotations = torch.from_dlpack(simulation.rotations)
        np.testing.assert_array_equal(rotations.cpu().numpy(), simulation.rotations.numpy())
        self.assertAlmostEqual(rotations[0, 0, 1, 0].item(), np.sin(0.1), places=5)

    def test_tensor_keeps_simulation(self):
        simulation = dambreak(1)
        position = torch.from_dlpack(simulation.fluid["Position"])
        expected = position.clone()
        del simulation
        gc.collect()
        other = dambreak(1)
        other.step(0.1)
        self.assertTrue(torch.equal(position, expected))


def faucet(num_envs, liquid=True, volume=0.1, outlet=True):
    """A tank with an opening in the ground, above an outlet, and a nozzle above it."""
    size = np.array([0.8, 0.8, 0.8])
    scene = hyle.Scene((-WALL, -WALL, -0.5), size + (WALL, WALL, 0.4), DP, num_envs, gravity=(0, 0, -1))
    shape = hyle.box((0, 0, 0), (0.8, 0.8, 0.2)) if liquid else None
    scene.set_fluid(shape, density=1.0, max_speed=2.0)
    walls = tank(size) - hyle.box((0, 0, 0.7), (0.8, 0.8, 1.1))  # open at the top
    if outlet:
        walls = walls - hyle.box((0.5, 0.2, -WALL - DP), (0.7, 0.6, DP))
        scene.add_outlet((0, 0, -0.5), (0.8, 0.8, -0.3))
    scene.add_solid("tank", walls)
    scene.add_inlet("nozzle", (0.3, 0.4, 0.8), (0, 0, -1), 0.12, volume, speed=0.5)
    return scene.build()


class Flow(unittest.TestCase):
    def test_volume(self):
        simulation = faucet(3, liquid=False, volume=0.06, outlet=False)
        area = simulation.inlet_area("nozzle")
        self.assertAlmostEqual(area / (np.pi * 0.12 ** 2), 1.0, delta=0.15)
        layer = round(area / DP ** 2)
        nozzle = 4 * layer
        np.testing.assert_array_equal(simulation.fluid.active_per_env(), nozzle)
        speeds = np.array([0.0, 0.4, 0.8])
        simulation.set_inlet("nozzle", speeds)
        simulation.step(1.01)
        entered = np.floor(speeds * 1.01 / DP + 0.5) * layer
        np.testing.assert_array_equal(simulation.fluid.active_per_env(), nozzle + entered)
        position = simulation.fluid.ordered("Position").numpy()
        active = simulation.fluid.ordered("Active").numpy() == 1
        self.assertEqual(simulation.fluid["Position"].shape[0], active.sum())
        self.assertGreater(position[0][active[0]][:, 2].min(), 0.8)  # closed
        falling = position[1][active[1]][:, 2]
        self.assertGreater(falling.min(), -DP)
        self.assertLess(falling.min(), 0.25)
        self.assertTrue((simulation.fluid.ordered("Mass").numpy() > 0).astype(int).sum() == active.sum())
        # the volume is finite and stays in the tank
        for _ in range(8):
            simulation.step(0.5)
        total = simulation.fluid.particles_per_env
        self.assertAlmostEqual(total * DP ** 3, 0.06, delta=0.5 * area * DP)
        np.testing.assert_array_equal(simulation.fluid.active_per_env()[1:], total)
        # the median, because the sloshing liquid may still climb at a wall
        height = 2 * np.median(simulation.fluid.ordered("Position").numpy()[2, :, 2])
        self.assertAlmostEqual(height, 0.06 / 0.64, delta=0.5 * DP)

    def test_speed_of_the_jet(self):
        simulation = faucet(1, liquid=False, volume=0.06, outlet=False)
        simulation.step(0.8)
        position = simulation.fluid.ordered("Position").numpy()[0]
        velocity = simulation.fluid.ordered("Velocity").numpy()[0]
        active = simulation.fluid.ordered("Active").numpy()[0] == 1
        distance = 0.8 - position[active, 2]
        speed = -velocity[active, 2]
        np.testing.assert_allclose(speed[distance < 0], 0.5, atol=1e-6)
        free = (distance > DP) & (distance < 0.45)
        self.assertGreater(free.sum(), 50)
        # slightly slower than free fall, because the jet contracts at the opening and the pressure in it is below zero there
        self.assertTrue((speed[free] < np.sqrt(0.5 ** 2 + 2 * distance[free]) + 0.01).all())
        self.assertTrue((speed[free] > np.sqrt(0.5 ** 2 + 2 * (distance[free] - 0.6 * 0.12))).all())

    def test_same_as_single_simulation_and_reset(self):
        single, many = faucet(1), faucet(4)
        speeds = np.array([0.5, 0.0, 0.5, 1.0])
        many.set_inlet("nozzle", speeds)
        many.step(0.4)
        many.reset([2])
        many.set_inlet("nozzle", speeds)
        for _ in range(4):
            single.step(0.25)
            many.step(0.25)
        counts = many.fluid.active_per_env()
        self.assertEqual(len(set(counts)), 4)
        self.assertEqual(counts[2], single.fluid.active_per_env()[0])
        position = many.fluid.ordered("Position").numpy()
        # the time steps are not the same, because they depend on all environments
        np.testing.assert_allclose(many.average_positions()[2], single.average_positions()[0], atol=0.01)
        active = many.fluid.ordered("Active").numpy() == 1
        np.testing.assert_allclose(many.average_positions()[3], position[3][active[3]].mean(axis=0), atol=1e-5)
        many.reset()
        np.testing.assert_array_equal(many.fluid.active_per_env(), faucet(1).fluid.active_per_env()[0])

    def test_same_environments(self):
        single, many = faucet(1), faucet(3)
        normals = many.solids.ordered("NormalDirection").numpy()
        np.testing.assert_array_equal(normals[1:], normals[:-1])
        many.step(0.3)
        many.reset()
        for _ in range(4):
            single.step(0.25)
            many.step(0.25)
        np.testing.assert_array_equal(many.fluid.active_per_env(), single.fluid.active_per_env()[0])
        position = many.fluid.ordered("Position").numpy()
        np.testing.assert_allclose(position, np.broadcast_to(single.fluid.ordered("Position").numpy(), position.shape),
                                   atol=10 * TOLERANCE)

    def test_outlet(self):
        simulation = faucet(2)
        simulation.set_inlet("nozzle", 0.0)
        before = simulation.fluid.active_per_env()
        for _ in range(8):
            simulation.step(0.5)
        after = simulation.fluid.active_per_env()
        self.assertTrue((after < 0.5 * before).all())
        position = simulation.fluid.ordered("Position").numpy()
        active = simulation.fluid.ordered("Active").numpy() == 1
        self.assertGreater(position[active][:, 2].min(), -0.3)
        removed = position[~active & (position[..., 2] < 0.7)]
        self.assertEqual(len(removed), (before - after).sum())
        self.assertLess(removed[:, 2].max(), -0.29)

    def test_everything_is_removed(self):
        scene = hyle.Scene((-0.2, -0.2, -0.2), (0.6, 0.6, 1.0), DP, 2, gravity=(0, 0, -1))
        scene.set_fluid(hyle.box((0, 0, 0.6), (0.4, 0.4, 0.8)), density=1.0, max_speed=2.0)
        scene.add_solid("plate", hyle.box((-0.2, -0.2, -0.2), (0.6, 0.6, -0.1)))
        scene.add_outlet((-0.2, -0.2, -0.1), (0.6, 0.6, 0.1))
        simulation = scene.build()
        for _ in range(6):
            simulation.step(0.3)
        np.testing.assert_array_equal(simulation.fluid.active_per_env(), 0)
        self.assertEqual(simulation.fluid["Position"].numpy().shape, (0, 3))
        simulation.reset([1])
        simulation.step(0.1)
        np.testing.assert_array_equal(simulation.fluid.active_per_env(), [0, 256])

    def test_errors(self):
        scene = hyle.Scene((-WALL, -WALL, -WALL), (1, 1, 1), DP)
        scene.add_solid("tank", tank((0.8, 0.8, 0.8)))
        scene.add_inlet("a", (0.4, 0.4, 0.9), (0, 0, -1), 0.1, 0.01)
        with self.assertRaisesRegex(hyle.Error, "nozzle of inlet 'a'"):
            scene.build()
        scene = hyle.Scene((-WALL, -WALL, -WALL), (1, 1, 1), DP)
        scene.add_solid("tank", tank((0.8, 0.8, 0.8)))
        scene.add_inlet("a", (0.4, 0.4, 0.7), (0, 0, -1), 0.1, 0.001)
        with self.assertRaisesRegex(hyle.Error, "volume of an inlet"):
            scene.build()
        with self.assertRaisesRegex(hyle.Error, "no inlet"):
            dambreak(1).inlet_speeds


def sand(size, height, gravity=(0, 0, -9.81), num_envs=1, **options):
    """A box filled with sand, whose walls are not in contact with the floor"""
    dp, wall = 0.01, 0.04
    half = size / 2
    scene = hyle.Scene((-half - wall, -half - wall, -wall), (half + wall, half + wall, height + wall), dp, num_envs, gravity, forces=True)
    scene.set_granular(hyle.box((-half, -half, 0), (half, half, height)), max_speed=np.sqrt(2 * 9.81 * height), **options)
    scene.add_solid("floor", hyle.box((-half, -half, -wall), (half, half, 0)))
    scene.add_solid("walls", hyle.box((-half - wall, -half - wall, -wall), (half + wall, half + wall, height))
                    - hyle.box((-half, -half, -1), (half, half, 1)))
    return scene.build()


class Granular(unittest.TestCase):
    def test_at_rest(self):
        height, density = 0.1, 1600.0
        simulation = sand(0.1, height, num_envs=2, density=density)
        before = simulation.granular.ordered("Position").numpy()
        stress = simulation.granular.ordered("StressTensor3D").numpy()[0]
        np.testing.assert_allclose(stress[:, 2, 2], -density * 9.81 * (height - before[0, :, 2]), atol=0.06 * density * 9.81 * height)
        np.testing.assert_allclose(stress[:, 0, 0], 0.5 * stress[:, 2, 2], rtol=1e-3)  # 1 - sin(30 degrees)
        simulation.step(0.4)
        simulation.step(0.1)
        weight = density * 9.81 * 0.1 * 0.1 * height
        forces = simulation.forces.numpy()
        np.testing.assert_allclose(forces.sum(axis=1)[:, 2], -weight, rtol=0.01)
        np.testing.assert_allclose(forces.sum(axis=1)[:, :2], 0.0, atol=0.01 * weight)
        self.assertLess(np.abs(simulation.granular.ordered("Position").numpy() - before).max(), 0.01)
        stress = simulation.granular.ordered("StressTensor3D").numpy()[0]
        # the particles next to the walls have a larger stress, which decreases with the spacing
        center = (np.abs(before[0, :, :2]) < 0.021).all(axis=1)
        slope = np.polyfit(before[0, center, 2], stress[center, 2, 2], 1)[0]
        self.assertAlmostEqual(slope / (density * 9.81), 1.0, delta=0.1)

    def test_collapse(self):
        """The spreading of a column, and that it does not depend on the direction of the axes. The experiments of Lube et al.,
        J. Fluid Mech. 508 (2004), give 1.24 for the increase of the radius, which is smaller for this coarse resolution."""
        radius, dp, increases = 0.1, 0.0125, []
        for axis, angle in ((2, 30.0), (1, 30.0), (2, 40.0)):
            def turned(*vector):  # so that the last axis becomes the given one
                return np.roll(np.array(vector, float), axis - 2)

            scene = hyle.Scene(turned(-0.3, -0.3, -0.05), turned(0.3, 0.3, 0.15), dp, gravity=turned(0, 0, -9.81))
            scene.set_granular(hyle.cylinder((0, 0, 0), turned(0, 0, radius), radius), friction_angle=angle, max_speed=1.4)
            scene.add_solid("floor", hyle.box(turned(-0.3, -0.3, -0.05), turned(0.3, 0.3, 0)))
            simulation = scene.build()
            simulation.step(0.5)
            position = np.delete(simulation.granular.ordered("Position").numpy()[0], axis, axis=1)
            increases.append(np.percentile(np.linalg.norm(position, axis=1), 99) / radius - 1)
        self.assertAlmostEqual(increases[0], 1.24, delta=0.4)
        self.assertAlmostEqual(increases[1], increases[0], delta=0.05)
        self.assertLess(increases[2], increases[0] - 0.1)

    def test_errors(self):
        for options, message in (({"friction_angle": 0.0}, "friction angle"), ({"cohesion": -1.0}, "cohesion"),
                                 ({"poisson_ratio": 0.5}, "Poisson ratio")):
            with self.assertRaisesRegex(hyle.Error, message):
                sand(0.1, 0.1, **options)
        scene = hyle.Scene((-WALL, -WALL, -WALL), (1, 1, 1), DP)
        scene.set_granular(hyle.box((0, 0, 0), (0.8, 0.8, 0.2)))
        scene.add_solid("tank", tank((0.8, 0.8, 0.8)))
        scene.add_inlet("a", (0.4, 0.4, 0.7), (0, 0, -1), 0.1, 0.01)
        with self.assertRaisesRegex(hyle.Error, "only possible for liquids"):
            scene.build()
        with self.assertRaisesRegex(hyle.Error, "but a granular material"):
            sand(0.1, 0.1).fluid


class Soft(unittest.TestCase):
    """An elastic cube of 4 cm between rigid solids"""
    DX, SIZE, DENSITY = 0.004, 0.04, 1000.0
    WEIGHT = DENSITY * SIZE**3 * 9.81

    def scene(self, num_envs=1, **options):
        half, wall = self.SIZE / 2, 4 * self.DX
        scene = hyle.Scene((-0.08, -0.08, -wall), (0.08, 0.08, 0.12), self.DX, num_envs=num_envs)
        scene.add_solid("floor", hyle.box((-0.08, -0.08, -wall), (0.08, 0.08, 0)))
        scene.set_soft(hyle.box((-half, -half, 0), (half, half, self.SIZE)), 5.0e4, self.DENSITY, **options)
        return scene

    def test_rest_on_slope_and_reset(self):
        simulation = self.scene(num_envs=3).build()
        angle = np.radians(20)  # less than the friction angle of 26.6 degrees
        simulation.set_gravity((9.81 * np.sin(angle), 0, -9.81 * np.cos(angle)), [1, 2])
        simulation.step(0.3)
        first = simulation.average_positions()
        simulation.step(0.2)
        np.testing.assert_allclose(simulation.average_positions(), first, atol=2.0e-4)
        np.testing.assert_allclose(simulation.soft_forces.numpy()[0, 0], (0, 0, -self.WEIGHT), atol=0.05 * self.WEIGHT)
        np.testing.assert_allclose(simulation.soft_forces.numpy()[1, 0, 0], self.WEIGHT * np.sin(angle), atol=0.05 * self.WEIGHT)
        others = simulation.soft.ordered("Position").numpy()[:2].copy()
        simulation.reset(2)
        positions = simulation.soft.ordered("Position").numpy()
        np.testing.assert_array_equal(positions[:2], others)
        np.testing.assert_allclose(positions[2].min(axis=0), (-0.018, -0.018, 0.002), atol=1.0e-5)
        self.assertEqual(np.abs(simulation.soft.ordered("Velocity").numpy()[2]).max(), 0.0)

    def test_rest(self):
        """A cube at rest does not creep, also not in environments far from the origin and with single precision."""
        simulation = self.scene(num_envs=16).build()
        simulation.step(0.5)
        start = simulation.soft.ordered("LocalPosition").numpy().copy()
        simulation.step(1.5)
        moved = np.abs(simulation.soft.ordered("LocalPosition").numpy() - start).max(axis=(1, 2))
        self.assertLess(moved.max(), 5.0e-6)

    def test_grip(self):
        """Two plates press the cube, lift it and hold it, if the friction is sufficient.
        They cover the sides, as edges would also hold the cube without friction."""
        half, wall = self.SIZE / 2, 4 * self.DX
        for friction, is_held in ((0.5, True), (0.02, False)):
            scene = self.scene(friction=friction)
            for name, side in (("left", -1), ("right", 1)):
                inner, outer = side * half, side * (half + wall)
                scene.add_solid(name, hyle.box((min(inner, outer), -half - 0.01, 0.004), (max(inner, outer), half + 0.01, 0.06)), moving=True)
            simulation = scene.build()
            for duration, closing, lifting in ((0.1, 0.02, 0), (0.2, 0, 0.15), (0.3, 0, 0)):
                simulation.set_velocity("left", (closing, 0, lifting))
                simulation.set_velocity("right", (-closing, 0, lifting))
                simulation.step(duration)
            height = simulation.average_positions()[0, 2]
            if is_held:
                self.assertAlmostEqual(height, self.SIZE / 2 + 0.03, delta=0.002)
                simulation.step(0.1)  # the averages above include stopping the cube
                forces = simulation.soft_forces.numpy()[0]
                self.assertAlmostEqual(-forces[1:, 2].sum() / self.WEIGHT, 1, delta=0.05)
                self.assertAlmostEqual(forces[1, 0] / forces[2, 0], -1, delta=0.05)
            else:
                self.assertLess(height, self.SIZE / 2 + 0.01)

    def test_floating(self):
        """A light cube floats with the right draft. An environment is reset while the other one continues."""
        size, wall, depth = 0.1, 4 * self.DX, 0.06
        half = size / 2
        scene = hyle.Scene((-half - wall, -half - wall, -wall), (half + wall, half + wall, 0.12), self.DX, num_envs=2)
        scene.add_solid("tank", hyle.box((-half - wall, -half - wall, -wall), (half + wall, half + wall, 0.12))
                        - hyle.box((-half, -half, 0), (half, half, 0.2)))
        scene.set_fluid(hyle.box((-half, -half, 0), (half, half, depth)), 1000.0, max_speed=1.0)
        bottom = depth - self.SIZE / 2
        cube = hyle.box((-self.SIZE / 2, -self.SIZE / 2, bottom), (self.SIZE / 2, self.SIZE / 2, bottom + self.SIZE))
        scene.set_soft(cube, 3.0e4, 500.0, friction=0.0)
        simulation = scene.build()
        water = simulation.fluid.particles_per_env * self.DX ** 3
        simulation.step(1.0)
        centers = []
        for _ in range(25):
            simulation.step(0.02)
            centers.append(simulation.soft.ordered("Position").numpy()[:, :, 2].mean(axis=1))
        draft = (water / size ** 2 - np.mean(centers, axis=0) + self.SIZE / 2) / self.SIZE / (1 - (self.SIZE / size) ** 2)
        np.testing.assert_allclose(draft, 0.5, atol=0.06)  # half of a particle distance is 0.05
        before = [body.ordered("Position").numpy()[0].copy() for body in (simulation.fluid, simulation.soft)]
        simulation.reset(1)
        for body, positions in zip((simulation.fluid, simulation.soft), before):
            np.testing.assert_array_equal(body.ordered("Position").numpy()[0], positions)
        self.assertAlmostEqual(simulation.soft.ordered("Position").numpy()[1, :, 2].mean(), depth, places=5)

    def test_gliding_in_liquid(self):
        """The resistance is that of a rigid cube, and the total momentum only changes by the force on the tank."""
        half, wall, depth = 0.08, 4 * self.DX, 0.2
        speeds = {}
        for kind in ("soft", "rigid"):
            scene = hyle.Scene((-half - wall, -half - wall, -wall), (half + wall, half + wall, depth + 0.04), self.DX, forces=True)
            scene.set_fluid(hyle.box((-half, -half, 0), (half, half, depth)), 1000.0, max_speed=1.5, viscosity=1.0e-3)
            scene.add_solid("tank", hyle.box((-half - wall, -half - wall, -wall), (half + wall, half + wall, depth + 0.04))
                            - hyle.box((-half, -half, 0), (half, half, 2 * depth)))
            cube = hyle.box((-0.048, -0.02, 0.06), (-0.008, 0.02, 0.1))
            if kind == "soft":
                scene.set_soft(cube, 1.0e5, 1000.0, friction=0.0)
            else:
                scene.add_solid("cube", cube, density=1000.0)
            simulation = scene.build()
            simulation.step(0.1)
            if kind == "soft":
                velocity = simulation.soft["Velocity"].numpy()
                velocity[:, 0] += 0.1
                simulation.soft["Velocity"].assign(velocity)

                def momentum():
                    return sum(body.ordered("Velocity").numpy()[0].astype(float).sum(axis=0) for body in (simulation.fluid, simulation.soft))

                mass = simulation.fluid.particles_per_env + simulation.soft.particles_per_env
                before = momentum()
                simulation.step(0.1)
                change = (momentum() - before) / 0.1
                weight = mass * 9.81
                np.testing.assert_allclose(simulation.forces.numpy()[0, 0] / (1000 * self.DX**3) / weight,
                                           (np.array((0, 0, -weight)) - change) / weight, atol=2e-3)
                speeds[kind] = simulation.soft.ordered("Velocity").numpy()[0, :, 0].mean()
            else:
                simulation.velocities.assign(simulation.velocities.numpy() + [[[0, 0, 0], [0.1, 0, 0]]])
                simulation.step(0.1)
                speeds[kind] = simulation.velocities.numpy()[0, 1, 0]
        self.assertGreater(speeds["soft"], 0.03)
        self.assertAlmostEqual(speeds["soft"], speeds["rigid"], delta=0.015)

    def test_layer_below_liquid(self):
        """The water compresses a soft layer between walls by its weight."""
        half, wall, height, depth = 0.04, 4 * self.DX, 0.04, 0.08
        scene = hyle.Scene((-half - wall, -half - wall, -wall), (half + wall, half + wall, 0.16), self.DX)
        scene.add_solid("tank", hyle.box((-half - wall, -half - wall, -wall), (half + wall, half + wall, 0.16))
                        - hyle.box((-half, -half, 0), (half, half, 0.2)))
        scene.set_soft(hyle.box((-half, -half, 0), (half, half, height)), 2.0e4, 1000.0, 0.45, friction=0.0)
        scene.set_fluid(hyle.box((-half, -half, height), (half, half, height + depth)), 1000.0, max_speed=1.0)
        simulation = scene.build()
        start = simulation.soft.ordered("Position").numpy()[0].copy()
        simulation.step(0.6)
        simulation.step(0.4)
        weight = 1000 * 9.81 * (height + depth) * (2 * half) ** 2
        self.assertAlmostEqual(-simulation.soft_forces.numpy()[0, 0, 2] / weight, 1, delta=0.05)
        moved = start - simulation.soft.ordered("Position").numpy()[0]
        surface = start[:, 2] > height - self.DX
        exact = 0.50e-3  # for uniaxial strain, with the weight of the layer
        self.assertAlmostEqual(moved[surface, 2].mean() / exact, 1.1, delta=0.2)
        self.assertLess(np.abs(moved[:, :2]).max(), 0.05 * self.DX)

    def test_free_solid_on_fixed_body(self):
        half = self.SIZE / 2
        scene = self.scene(fixed=hyle.box((-half, -half, 0), (half, half, self.DX)))
        scene.add_solid("weight", hyle.box((-0.012, -0.012, self.SIZE), (0.012, 0.012, self.SIZE + 0.024)), density=3000)
        simulation = scene.build()
        simulation.step(0.5)
        simulation.step(0.2)
        mass = 3000 * 0.024**3
        self.assertAlmostEqual(simulation.soft_forces.numpy()[0, 1, 2] / (9.81 * mass), 1, delta=0.05)
        self.assertLess(simulation.translations.numpy()[0, 1, 2], -1.0e-4)
        positions = simulation.soft.ordered("Position").numpy()[0]
        start = simulation.soft.ordered("InitialPosition").numpy()[0]
        fixed = start[:, 2] < self.DX
        np.testing.assert_array_equal(positions[fixed], start[fixed])

    def test_errors(self):
        simulation = self.scene().build()
        with self.assertRaises(hyle.Error):
            simulation.medium["Velocity"]
        with self.assertRaises(hyle.Error):
            simulation.energies()
        scene = self.scene()
        scene.set_granular(hyle.box((-0.08, -0.08, 0.05), (0.08, 0.08, 0.1)))
        with self.assertRaises(hyle.Error):
            scene.build()
        scene = self.scene()
        scene.add_solid("box", hyle.box((-0.01, -0.01, 0.02), (0.01, 0.01, 0.05)))
        with self.assertRaises(hyle.Error):
            scene.build()


if __name__ == "__main__":
    unittest.main()
