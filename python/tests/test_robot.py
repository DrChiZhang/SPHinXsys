"""Tests of hyle.robot with a simple robot, which is written by the test. Skipped without the package mujoco."""
import json
import os
import sys
import tempfile
import unittest

import numpy as np

import hyle

try:
    from hyle import robot
except ImportError:
    robot = None
try:
    from hyle.recording import Recorder
except ImportError:
    Recorder = None

AXES = {"x": "1 0 0", "y": "0 1 0", "z": "0 0 1"}


def joint(kind, axis, limit):
    return f'<joint name="{kind}_{axis}" type="{kind}" axis="{AXES[axis]}" range="-{limit} {limit}" limited="true" armature="0.1"/>'


ARM = f"""<mujoco><compiler angle="radian"/><worldbody><body name="arm">
<inertial pos="0 0 0" mass="1" diaginertia="0.01 0.01 0.01"/>
<geom type="sphere" size="0.03"/>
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
        cls.gripper = robot.Gripper("gripper.xml", "palm", open=0.19, closed=0.0, grasp_position=(0, 0, 0.1), fingers=(
            robot.Finger("left", (-0.03, 0.0, 0.07), (0.03, 0.06, 0.13)), robot.Finger("right", (-0.03, -0.06, 0.07), (0.03, 0.0, 0.13))))
        cls.simulation = cls.cell().build()

    @classmethod
    def tearDownClass(cls):
        cls.folder.cleanup()

    @classmethod
    def cell(cls, num_envs=2, is_granular=False, **options):
        scene = hyle.Scene(lower=(-0.3, -0.3, -0.1), upper=(0.3, 0.3, 0.9), spacing=DP, num_envs=num_envs)
        content = hyle.box((-CUP / 2, -CUP / 2, WALL), (CUP / 2, CUP / 2, WALL + 0.2))
        if is_granular:
            scene.set_granular(content, density=800.0, max_speed=2.0)  # as plastic pellets
        else:
            scene.set_fluid(content, max_speed=1.0)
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
        with self.assertRaisesRegex(robot.UnreachableError, "environment 1, it reached 10 of 11") as raised:
            simulation.inverse_kinematics_path(positions, rotations)
        self.assertEqual(raised.exception.environments, [1])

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

    def test_lifting_sand(self):
        simulation = self.cell(1, is_granular=True).build()
        self.assertAlmostEqual(simulation.interval, 0.004)
        weight = 9.81 * 800 * DP ** 3 * simulation.liquid.granular.particles_per_env
        down = np.diag([1.0, -1.0, -1.0])
        simulation.set_joint_positions(simulation.inverse_kinematics((0, 0, 0.24), down)[0])
        simulation.step(0.3)
        empty = simulation.joint_torques[0, 2]
        simulation.set_gripper(1.0)
        simulation.step(0.4)
        for lifted in np.linspace(0.0, 0.1, 11)[1:]:
            simulation.set_joint_targets(simulation.inverse_kinematics((0, 0, 0.24 + lifted), down)[0])
            simulation.step(0.04)
        simulation.step(0.4)
        loads = []
        for _ in range(20):
            simulation.step(0.02)
            loads.append(simulation.joint_torques[0, 2])
        self.assertAlmostEqual(np.mean(loads) - empty, 2.0 * 9.81 + weight, delta=0.05 * weight)

    def test_lifting_water_with_soft_body(self):
        """The arm carries the cup, the water and a soft cube in it."""
        cell, half = self.cell(1), 0.05
        cell.scene.set_soft(hyle.box((-half, -half, WALL), (half, half, WALL + 2 * half)), 3.0e4, 1500.0, 0.45, friction=0.5)
        simulation = cell.build()
        liquid = simulation.liquid
        weight = 9.81 * DP ** 3 * (1000 * liquid.fluid.particles_per_env + 1500 * liquid.soft.particles_per_env)
        down = np.diag([1.0, -1.0, -1.0])
        simulation.set_joint_positions(simulation.inverse_kinematics((0, 0, 0.24), down)[0])
        simulation.step(0.3)
        empty = simulation.joint_torques[0, 2]
        simulation.set_gripper(1.0)
        simulation.step(0.4)
        for lifted in np.linspace(0.0, 0.1, 11)[1:]:
            simulation.set_joint_targets(simulation.inverse_kinematics((0, 0, 0.24 + lifted), down)[0])
            simulation.step(0.04)
        simulation.step(0.4)
        loads = []
        for _ in range(20):
            simulation.step(0.02)
            loads.append(simulation.joint_torques[0, 2])
        self.assertAlmostEqual(np.mean(loads) - empty, 2.0 * 9.81 + weight, delta=0.05 * weight)
        _, positions = simulation.snapshot()
        self.assertEqual(len(positions), liquid.fluid.particles_per_env + simulation.soft_particles)

    def test_lifting_soft_body(self):
        """The fingers hold a soft cube by friction, and the arm carries its weight."""
        size, density = 0.12, 200.0
        scene = hyle.Scene(lower=(-0.3, -0.3, -0.1), upper=(0.3, 0.3, 0.9), spacing=DP, num_envs=2)
        scene.set_soft(hyle.box((-size / 2, -size / 2, 0), (size / 2, size / 2, size)), 3.0e4, density, 0.45, friction=0.8)
        cell = robot.Cell(scene, self.arm, self.gripper, base=(0, 0, 0.6), models=self.folder.name)
        cell.add_object("table", [robot.Box((-0.3, -0.3, -0.1), (0.3, 0.3, 0.0))])
        fingers = cell.add_fingers()
        simulation = cell.build()
        self.assertAlmostEqual(simulation.interval, 0.002)
        index = [simulation.liquid.solid_names.index(name) for name in fingers]
        weight, down = 9.81 * density * size ** 3, np.diag([1.0, -1.0, -1.0])
        simulation.set_joint_positions(simulation.inverse_kinematics((0, 0, 0.06), down)[0])
        simulation.step(0.3)
        empty = simulation.joint_torques[:, 2].copy()
        self.assertEqual(np.abs(simulation.liquid.soft_forces.numpy()[:, index]).max(), 0.0)
        simulation.set_gripper(1.0 - 0.05 / 0.19)
        simulation.step(0.4)
        for lifted in np.linspace(0.0, 0.1, 11)[1:]:
            simulation.set_joint_targets(simulation.inverse_kinematics((0, 0, 0.06 + lifted), down)[0])
            simulation.step(0.04)
        simulation.step(0.5)
        heights = simulation.liquid.soft.ordered("Position").numpy()[..., 2].mean(axis=1)
        np.testing.assert_allclose(heights, 0.06 + 0.1, atol=0.01)
        forces = simulation.liquid.soft_forces.numpy()[:, index]
        np.testing.assert_allclose(-forces[..., 2].sum(axis=1), weight, rtol=0.05)
        np.testing.assert_allclose(simulation.joint_torques[:, 2] - empty, weight, rtol=0.05)

    def test_collision_of_arm(self):
        """A path on which the arm runs into an object is refused."""
        cell = self.cell(1)
        cell.add_object("post", [robot.Box((0.15, -0.02, 0.0), (0.2, 0.02, 0.9))], liquid=False)
        simulation, down = cell.build(), np.diag([1.0, -1.0, -1.0])
        path = np.zeros((11, 1, 3)) + (0, 0, 0.4)
        path[:, 0, 0] = np.linspace(0.0, 0.05, 11)
        simulation.inverse_kinematics_path(path, np.broadcast_to(down, (11, 1, 3, 3)))
        path[:, 0, 0] = np.linspace(0.0, 0.17, 11)
        with self.assertRaisesRegex(robot.UnreachableError, "post"):
            simulation.inverse_kinematics_path(path, np.broadcast_to(down, (11, 1, 3, 3)))

    @unittest.skipIf(Recorder is None, "needs the package pyarrow")
    def test_recording(self):
        """Two episodes with chunks of a policy, and the second one is stopped by an error. The motion is the same without the recorder."""
        import pyarrow.parquet
        sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "tools"))
        import ire_views
        import validate_ire
        cell = self.cell()
        cell.add_camera("front", (1.5, -1.5, 1.0), (0, 0, 0.3))
        cell.add_camera("wrist", (-0.3, 0, -0.2), (0, 0, 0), up=(-1, 0, 0), on_gripper=True)
        simulation = cell.build()
        rate, steps, executed, results = 20, 8, 3, []
        for root in (None, os.path.join(self.folder.name, "data")):
            simulation.reset()
            recorder = None
            if root:
                recorder = Recorder(simulation, size=(64, 48))
                session = recorder.begin_session(root, "test", "policy_eval", rate, "abs", "none", os.path.dirname(__file__), chunk=(4, executed))
                for env in range(2):
                    recorder.begin_episode(env, f"episode{env}", "policy_rollout", {"name": "test", "instruction": "move"},
                                           {"layout_id": env, "split": "test", "params": {}}, policy={"name": "test", "checkpoint": "none"})
            path = []
            for k in range(steps):
                target = np.full((2, 6), 0.01 * (k + 1)) * ((1,), (-1,))
                for env in range(2 if recorder else 0):
                    if k % executed == 0:
                        recorder.log_inference(env, np.zeros((4, 7)), executed, 1.5, {"images": {"front": k}, "state_row": k})
                    recorder.log_step(env, target[env], 0.5, np.zeros(7), "policy", {"step": k})
                simulation.set_joint_targets(target)
                simulation.set_gripper(0.5)
                simulation.step(1 / rate)
                path.append(simulation.joint_positions.copy())
            results.append(np.array(path))
        # the scatter is that of the forces of the liquid
        np.testing.assert_allclose(results[0], results[1], atol=1e-4)
        outcome = {"success": True, "failure_type": None, "milestones": {}, "metrics": {}}
        segments = {"rules_version": "test", "rules": {}, "segments": [{"phase": "a", "start": 0, "end": 5}, {"phase": "b", "start": 5, "end": 9}]}
        recorder.end_episode(0, "success", outcome, segments, {"step": steps})
        segments["segments"][1]["end"] = 8
        recorder.end_episode(1, "exception", {**outcome, "success": False, "failure_type": "simulation_failed"}, segments)
        recorder.end_session()

        _, episodes, _, errors = validate_ire.validate(session)
        self.assertEqual(errors, [])
        self.assertEqual([episode["n_steps"] for episode in episodes], [8, 7])
        file = os.path.join(session, "episodes", "episode0", "steps.parquet")
        table = pyarrow.parquet.read_table(file)
        np.testing.assert_allclose(table["receipt.reached.arm_q"].to_pylist()[:-1], results[1][:, 0], atol=1e-6)
        self.assertEqual(table["action.chunk_index"].to_pylist(), [0, 0, 0, 1, 1, 1, 2, 2, None])
        # the views
        sft, icl = (os.path.join(self.folder.name, name) for name in ("sft", "icl"))
        self.assertEqual(ire_views.to_sft_view(session, sft), 1)
        self.assertEqual(ire_views.to_icl_view(session, icl), 2)
        actions = pyarrow.parquet.read_table(os.path.join(sft, "data", "chunk-000", "episode_000000.parquet"))["action"].to_pylist()
        np.testing.assert_allclose(actions, [[0.01 * (k + 1)] * 6 + [0.5] for k in range(steps)], atol=1e-6)
        with open(os.path.join(icl, "episode0.json")) as source:
            text = source.read()
        self.assertNotIn("privileged", text)
        self.assertEqual([(part["type"], part.get("steps") or part["omitted_steps"]) for part in json.loads(text)["sequence"]],
                         [("chunk", [0, 3]), ("gap", [3, 5]), ("chunk", [5, 8])])
        # errors are found
        rows = table.to_pylist()
        rows[4]["action.cmd.hand"], rows[2]["receipt.reached.hand"] = None, [0.7]
        pyarrow.parquet.write_table(pyarrow.Table.from_pylist(rows[:-1], schema=table.schema), file)
        errors = "\n".join(validate_ire.validate(session)[-1])
        for message in ("8 rows for 8 steps", "action.cmd.hand is missing", "receipt.reached.hand is not the next", "9 images of front for 8 rows"):
            self.assertIn(message, errors)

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
