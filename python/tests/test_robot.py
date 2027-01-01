"""Tests of hyle.robot with a simple robot, which is written by the test. Skipped without the package mujoco."""
import os
import tempfile
import unittest

import numpy as np

import hyle

try:
    from hyle import robot
except ImportError:
    robot = None

AXES = {"x": "1 0 0", "y": "0 1 0", "z": "0 0 1"}


def joint(kind, axis, limit):
    return f'<joint name="{kind}_{axis}" type="{kind}" axis="{AXES[axis]}" range="-{limit} {limit}" limited="true" armature="0.1"/>'


ARM = f"""<mujoco><compiler angle="radian"/><worldbody><body name="arm">
<inertial pos="0 0 0" mass="1" diaginertia="0.01 0.01 0.01"/>
{"".join(joint("slide", axis, 1) for axis in "xyz")}{"".join(joint("hinge", axis, 3) for axis in "xyz")}
<site name="attachment_site" quat="0 1 0 0"/></body></worldbody>
<actuator>{"".join(f'<position name="slide_{a}" joint="slide_{a}" kp="5000" kv="300"/>' for a in "xyz")}
{"".join(f'<position name="hinge_{a}" joint="hinge_{a}" kp="200" kv="20"/>' for a in "xyz")}</actuator></mujoco>"""
GRIPPER = """<mujoco><worldbody><body name="palm"><inertial pos="0 0 0" mass="0.2" diaginertia="0.001 0.001 0.001"/>
<body name="left"><joint name="left" type="slide" axis="0 1 0" range="0 0.2" limited="true"/>
<geom type="box" size="0.03 0.01 0.03" pos="0 0.01 0.1" mass="0.05"/></body>
<body name="right"><joint name="right" type="slide" axis="0 -1 0" range="0 0.2" limited="true"/>
<geom type="box" size="0.03 0.01 0.03" pos="0 -0.01 0.1" mass="0.05"/></body></body></worldbody>
<tendon><fixed name="fingers"><joint joint="left" coef="0.5"/><joint joint="right" coef="0.5"/></fixed></tendon>
<equality><joint joint1="left" joint2="right"/></equality>
<actuator><position name="fingers" tendon="fingers" kp="1000" kv="50"/></actuator></mujoco>"""

DP = 0.02
WALL = 4 * DP
CUP = 0.2  # inner width


@unittest.skipIf(robot is None, "needs the package mujoco")
class Robot(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.folder = tempfile.TemporaryDirectory()
        for name, text in (("arm.xml", ARM), ("gripper.xml", GRIPPER)):
            with open(os.path.join(cls.folder.name, name), "w") as file:
                file.write(text)
        cls.arm = robot.Arm("arm.xml", (0, 0, 0, 0, 0, 0))
        cls.gripper = robot.Gripper("gripper.xml", "palm", open=0.19, closed=0.0, grasp_position=(0, 0, 0.1))
        cls.simulation = cls.cell().build()

    @classmethod
    def tearDownClass(cls):
        cls.folder.cleanup()

    @classmethod
    def cell(cls, num_envs=2, **options):
        scene = hyle.Scene(lower=(-0.3, -0.3, -0.1), upper=(0.3, 0.3, 0.9), spacing=DP, num_envs=num_envs)
        scene.set_fluid(hyle.box((-CUP / 2, -CUP / 2, WALL), (CUP / 2, CUP / 2, WALL + 0.2)), max_speed=1.0)
        cell = robot.Cell(scene, cls.arm, cls.gripper, base=(0, 0, 0.6), models=cls.folder.name, **options)
        cell.add_object("table", [robot.Box((-0.3, -0.3, -0.1), (0.3, 0.3, 0.0))], liquid=False)
        cell.add_object("cup", robot.open_box((-CUP / 2, -CUP / 2, WALL), (CUP / 2, CUP / 2, WALL + 0.28), WALL), mass=2.0)
        return cell

    def setUp(self):
        self.simulation.reset()

    def test_path(self):
        simulation = self.simulation
        times = np.linspace(0, 1, 11)
        positions = np.array([[(0.1 * t, 0.05 * env, 0.4 + 0.1 * t) for env in range(2)] for t in times])
        down = np.diag([1.0, -1.0, -1.0])
        rotations = np.array([[robot.rotation((0, 0, 1), 0.5 * t) @ down] * 2 for t in times])
        path = simulation.inverse_kinematics_path(positions, rotations)
        self.assertEqual(path.shape, (11, 2, 6))
        simulation.set_joint_positions(path[-1])
        position, matrix = simulation.grasp_pose()
        np.testing.assert_allclose(position, positions[-1], atol=1e-3)
        np.testing.assert_allclose(matrix, rotations[-1], atol=2e-3)
        positions[-1, 1, 0] = 5.0
        with self.assertRaisesRegex(hyle.Error, "environment 1, it reached 10 of 11"):
            simulation.inverse_kinematics_path(positions, rotations)

    def test_lifting_water(self):
        """One robot lifts and tilts the cup, the other one does not close the gripper."""
        simulation = self.simulation
        weight = 9.81 * 1000 * DP ** 3 * simulation.liquid.fluid.particles_per_env
        down = np.diag([1.0, -1.0, -1.0])
        height = 0.24
        joints, error = simulation.inverse_kinematics((0, 0, height), down)
        self.assertLess(error.max(), 1e-3)
        simulation.set_joint_positions(joints)
        simulation.step(0.3)
        empty = simulation.joint_torques[:, 2].copy()
        simulation.set_gripper([1.0, 0.0])
        simulation.step(0.5)
        for lifted in np.linspace(0.0, 0.2, 21)[1:]:
            simulation.set_joint_targets(simulation.inverse_kinematics((0, 0, height + lifted), down)[0])
            simulation.step(0.03)
        simulation.step(0.5)
        loads = []
        for _ in range(20):
            simulation.step(0.02)
            loads.append(simulation.joint_torques[:, 2])
        load = np.mean(loads, axis=0) - empty
        np.testing.assert_allclose(load, [2.0 * 9.81 + weight, 0.0], atol=0.05 * weight)
        position, _ = simulation.object_pose("cup")
        sag = (2.0 * 9.81 + weight) / 5000  # of the position control, whose stiffness is 5000 N/m
        np.testing.assert_allclose(position[:, 2] - 0.18, [0.2 - sag, 0.0], atol=0.01)

        tilted = robot.rotation((1, 0, 0), 0.3) @ down
        for angle in np.linspace(0, 0.3, 11):
            simulation.set_joint_targets(simulation.inverse_kinematics((0, 0, height + 0.2), robot.rotation((1, 0, 0), angle) @ down)[0])
            simulation.step(0.03)
        simulation.step(0.2)
        # the cup in the liquid follows that of MuJoCo
        position, matrix = simulation.object_pose("cup")
        liquid = simulation.liquid
        np.testing.assert_allclose(liquid.rotations.numpy()[:, 0], matrix, atol=1e-4)
        np.testing.assert_allclose(liquid.translations.numpy()[:, 0] + (0, 0, 0.18), position, atol=1e-4)
        np.testing.assert_allclose(simulation.grasp_pose()[1][0], tilted, atol=0.1)
        self.assertAlmostEqual(np.arccos(matrix[0, 2, 2]), 0.3, delta=0.05)

        # only one of them is reset
        simulation.reset([0])
        position = simulation.object_pose("cup")[0]
        np.testing.assert_allclose(position[0], (0, 0, 0.18), atol=1e-6)
        np.testing.assert_allclose(liquid.translations.numpy()[0, 0], 0.0, atol=1e-6)
        np.testing.assert_allclose(simulation.joint_targets[0], 0.0)
        self.assertGreater(np.abs(simulation.joint_targets[1]).max(), 0.1)

    def test_errors(self):
        with self.assertRaisesRegex(hyle.Error, "liquid=True"):
            self.cell().add_object("ball", [robot.Cylinder((0, 0, 0), (0, 0, 1), 1)], mass=1.0, liquid=False)
        with self.assertRaisesRegex(hyle.Error, "no site"):
            scene = hyle.Scene(lower=(0, 0, 0), upper=(1, 1, 1), spacing=0.1)
            robot.Cell(scene, robot.Arm("arm.xml", (0,) * 6, "flange"), self.gripper, models=self.folder.name)
        with self.assertRaisesRegex(hyle.Error, "home"):
            robot.Cell(scene, robot.Arm("arm.xml", (0,) * 5), self.gripper, models=self.folder.name)
        with self.assertRaisesRegex(hyle.Error, "needs a body"):
            robot.Cell(scene, self.arm, robot.Gripper("gripper.xml", "base", 0, 1, (0, 0, 0)), models=self.folder.name)


if __name__ == "__main__":
    unittest.main()
