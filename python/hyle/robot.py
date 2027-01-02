"""Robots handling the solids of a scene, computed by MuJoCo, one robot in each environment.

MuJoCo computes the robot, the objects and the contact between them, and :mod:`hyle` the liquid, the granular material or the soft body,
all called liquid here. The objects are in both: in the liquid they follow the motion computed by MuJoCo, where the forces of the liquid
act on them. The same is done for the fingers of the gripper, if they are added by :meth:`Cell.add_fingers` to touch a soft body.
Arms and grippers are exchanged by their names, see ``ARMS`` and ``GRIPPERS``, or by giving an :class:`Arm` or a :class:`Gripper`.

Requires the package mujoco, and for the models a copy of https://github.com/google-deepmind/mujoco_menagerie,
whose folder is given by the environment variable HYLE_ROBOT_MODELS.
"""
import os
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from functools import reduce
from operator import add

import mujoco
import numpy as np

from . import Error, box, cylinder, drawing, sphere


class UnreachableError(Error):
    """The robot can not follow a path in some environments, which are in the attribute ``environments``."""

    def __init__(self, message, environments):
        super().__init__(message)
        self.environments = environments


@dataclass(frozen=True)
class Arm:
    """``file`` is a MJCF or URDF file, relative to the folder of the models. The gripper is attached to the site ``attachment``.
    Each joint has one position actuator, in the order of the joints."""
    file: str
    home: tuple
    attachment: str = "attachment_site"


@dataclass(frozen=True)
class Finger:
    """The part of a finger which touches soft bodies: a box with the corners ``lower`` and ``upper`` in the frame of ``body``."""
    body: str
    lower: tuple
    upper: tuple


@dataclass(frozen=True)
class Gripper:
    """Has one actuator with the controls ``open`` and ``closed``.

    ``grasp_position`` is the point between the fingers in the frame of the body ``root``, in which z is the
    direction of the approach. The fingers move along y after a rotation about z by ``grasp_angle``.
    ``mount`` is the angle about z with which the gripper is fixed to the arm.
    ``stiffness`` multiplies the gain of the actuator, if the force given in the file is too small.
    ``fingers`` are only required for :meth:`Cell.add_fingers`."""
    file: str
    root: str
    open: float
    closed: float
    grasp_position: tuple
    grasp_angle: float = 0.0
    mount: float = 0.0
    stiffness: float = 1.0
    fingers: tuple = ()


ARMS = {
    "panda": Arm("franka_emika_panda/panda_nohand.xml", (0, 0, 0, -1.5708, 0, 1.5708, -0.7854)),
    "fr3": Arm("franka_fr3/fr3.xml", (0, 0, 0, -1.5708, 0, 1.5708, -0.7854)),
    "ur5e": Arm("universal_robots_ur5e/ur5e.xml", (-3.1416, -1.5708, 1.5708, -1.5708, -1.5708, 0)),
}
GRIPPERS = {
    # the force of the real hand is up to 70 N, the one in the file only 3 N
    "panda_hand": Gripper("franka_emika_panda/hand.xml", "hand", 255, 0, (0, 0, 0.1034), mount=-0.7854, stiffness=15,
                          fingers=tuple(Finger(name, (-0.009, 0.0, 0.020), (0.009, 0.012, 0.054)) for name in ("left_finger", "right_finger"))),
    "robotiq_2f85": Gripper("robotiq_2f85/2f85.xml", "base_mount", 0, 255, (0, 0, 0.1489), grasp_angle=1.5708,
                            fingers=tuple(Finger(name, (-0.011, -0.0066, 0.0), (0.011, 0.0054, 0.0375)) for name in ("left_pad", "right_pad"))),
}


@dataclass(frozen=True)
class Box:
    lower: tuple
    upper: tuple

    def shape(self):
        return box(self.lower, self.upper)

    def volume(self):
        return float(np.prod(np.subtract(self.upper, self.lower)))

    def geom(self, center):
        lower, upper = np.array(self.lower, float), np.array(self.upper, float)
        return {"type": mujoco.mjtGeom.mjGEOM_BOX, "pos": 0.5 * (lower + upper) - center, "size": 0.5 * (upper - lower)}


@dataclass(frozen=True)
class Cylinder:
    start: tuple
    end: tuple
    radius: float

    def shape(self):
        return cylinder(self.start, self.end, self.radius)

    def volume(self):
        return float(np.pi * self.radius ** 2 * np.linalg.norm(np.subtract(self.end, self.start)))

    def geom(self, center):
        ends = np.concatenate((np.subtract(self.start, center), np.subtract(self.end, center)))
        return {"type": mujoco.mjtGeom.mjGEOM_CYLINDER, "fromto": ends, "size": [self.radius, 0, 0]}


@dataclass(frozen=True)
class Sphere:
    center: tuple
    radius: float

    def shape(self):
        return sphere(self.center, self.radius)

    def volume(self):
        return float(4 / 3 * np.pi * self.radius ** 3)

    def geom(self, center):
        return {"type": mujoco.mjtGeom.mjGEOM_SPHERE, "pos": np.subtract(self.center, center), "size": [self.radius, 0, 0]}


def open_box(lower, upper, wall):
    """The parts of a container which is open at the top. ``lower`` and ``upper`` are the corners of the space in it."""
    (x0, y0, z0), (x1, y1, z1) = lower, upper
    return [Box((x0 - wall, y0 - wall, z0 - wall), (x1 + wall, y1 + wall, z0)),
            Box((x0 - wall, y0 - wall, z0), (x0, y1 + wall, z1)), Box((x1, y0 - wall, z0), (x1 + wall, y1 + wall, z1)),
            Box((x0, y0 - wall, z0), (x1, y0, z1)), Box((x0, y1, z0), (x1, y1 + wall, z1))]


def rotation(axis, angle):
    """The matrix of a rotation"""
    quaternion, matrix = np.zeros(4), np.zeros(9)
    mujoco.mju_axisAngle2Quat(quaternion, np.asarray(axis, float), angle)
    mujoco.mju_quat2Mat(matrix, quaternion)
    return matrix.reshape(3, 3)


def _rotation_vector(matrix):
    quaternion, vector = np.zeros(4), np.zeros(3)
    mujoco.mju_mat2Quat(quaternion, np.ascontiguousarray(matrix, float).ravel())
    mujoco.mju_quat2Vel(vector, quaternion, 1.0)
    return vector


class Cell:
    """A robot and the objects around it, in the frame of the environments of a :class:`hyle.Scene`.

    The robot itself is not in contact with the liquid and may be outside of the bounds of the scene."""

    def __init__(self, scene, arm="panda", gripper="panda_hand", base=(0.0, 0.0, 0.0), yaw=0.0, models=None, timestep=0.002):
        self.scene = scene
        self.arm = ARMS[arm] if isinstance(arm, str) else arm
        self.gripper = GRIPPERS[gripper] if isinstance(gripper, str) else gripper
        models = models or os.environ.get("HYLE_ROBOT_MODELS")
        if not models:
            raise Error("the folder of the robot models has to be given by models or HYLE_ROBOT_MODELS")
        self._objects = {}
        self._fingers = {}
        self._cameras = []
        self.spec = mujoco.MjSpec()
        option = self.spec.option
        option.timestep = timestep
        option.integrator = mujoco.mjtIntegrator.mjINT_IMPLICITFAST
        option.cone = mujoco.mjtCone.mjCONE_ELLIPTIC  # less slip of grasped objects
        option.impratio = 10
        option.gravity = scene._description.gravity
        self.spec.visual.headlight.ambient = (0.4, 0.4, 0.4)
        self.spec.visual.global_.offwidth, self.spec.visual.global_.offheight = 1920, 1080
        self.spec.add_texture(name="sky", type=mujoco.mjtTexture.mjTEXTURE_SKYBOX, builtin=mujoco.mjtBuiltin.mjBUILTIN_GRADIENT,
                              rgb1=(0.95, 0.96, 0.98), rgb2=(0.75, 0.8, 0.86), width=64, height=384)
        self.spec.worldbody.add_light(pos=(0.5, -1.0, 2.0), dir=(-0.3, 0.5, -1.0), type=mujoco.mjtLightType.mjLIGHT_DIRECTIONAL)

        arm_spec = self._load(models, self.arm.file)
        self._joints = [joint.name for joint in arm_spec.joints]
        self._actuators = [actuator.name for actuator in arm_spec.actuators]
        if not len(self.arm.home) == len(self._joints) == len(self._actuators):
            raise Error(f"{self.arm.file}: home and the actuators do not fit to the joints {self._joints}")
        gripper_spec = self._load(models, self.gripper.file)
        root = gripper_spec.body(self.gripper.root)
        if root is None or len(gripper_spec.actuators) != 1:
            raise Error(f"{self.gripper.file}: the gripper needs a body '{self.gripper.root}' and one actuator")
        self._grip = gripper_spec.actuators[0].name
        root.add_site(name="grasp", group=4, pos=self.gripper.grasp_position, quat=self._about_z(self.gripper.grasp_angle))
        attachment = arm_spec.site(self.arm.attachment)
        if attachment is None:
            raise Error(f"{self.arm.file}: there is no site '{self.arm.attachment}'")
        # the gripper is fixed to the site, without the rotation which its file may give to the root
        root.quat = self._about_z(self.gripper.mount)
        root.pos = (0, 0, 0)
        arm_spec.attach(gripper_spec, prefix="gripper/", site=attachment)
        frame = self.spec.worldbody.add_frame(pos=base, quat=self._about_z(yaw))
        self.spec.attach(arm_spec, prefix="robot/", frame=frame)
        for body in self.spec.bodies:  # as the controllers of the robots do
            if body.name.startswith("robot/"):
                body.gravcomp = 1.0

    @staticmethod
    def _about_z(angle):
        return np.cos(0.5 * angle), 0.0, 0.0, np.sin(0.5 * angle)

    @staticmethod
    def _load(models, file):
        spec = mujoco.MjSpec.from_file(os.path.join(models, file))
        for key in list(spec.keys):
            spec.delete(key)
        return spec

    def add_object(self, name, parts, mass=None, friction=1.0, color=(0.6, 0.6, 0.65, 1.0), liquid=True, **options):
        """A solid in the liquid and in MuJoCo. It can be moved by the robot if a ``mass`` is given, otherwise it is fixed.

        ``parts`` are instances of :class:`Box`, :class:`Cylinder` and :class:`Sphere`, which should not overlap.
        ``liquid=False`` is for fixed objects which the liquid does not reach, to save time."""
        if not liquid and mass is not None:
            raise Error(f"object '{name}' can only be moved with liquid=True")
        shape = reduce(add, (part.shape() for part in parts))
        center = 0.5 * np.add(*shape.bounds)
        if liquid:
            self.scene.add_solid(name, shape, moving=mass is not None, center=center, **options)
        body = self.spec.worldbody.add_body(name=name, pos=center)
        density = 1000.0 if mass is None else mass / sum(part.volume() for part in parts)
        for part in parts:
            body.add_geom(density=density, friction=(friction, 0.005, 0.0001), condim=4, rgba=color, **part.geom(center))
        if mass is not None:
            body.add_freejoint(name=name)
            self._objects[name] = center

    def add_fingers(self):
        """The fingers of the gripper touch the soft body, whose forces act on them. Returns their names in the scene.

        In the scene, they are boxes which are at the beginning below the upper bound, where there has to be free space."""
        if not self.scene._description.has_soft_body:
            raise Error("the fingers can only be added after a soft body, by Scene.set_soft")
        if not self.gripper.fingers:
            raise Error(f"{self.gripper.file}: the boxes of the fingers are not given")
        (lower, upper), spacing = (np.array(corner, float) for corner in self.scene._description.bounds), self.scene._description.spacing
        start = lower.copy()
        for finger in self.gripper.fingers:
            size = np.subtract(finger.upper, finger.lower)
            if size.min() < 3 * spacing:
                raise Error(f"a finger needs a thickness of 3 spacings, but is only {size.min()} thick")
            start[2] = lower[2] + np.floor((upper[2] - lower[2] - size[2]) / spacing + 1.0e-6) * spacing
            name = "finger_" + finger.body
            self.scene.add_solid(name, box(start, start + size), moving=True, center=start + 0.5 * size)
            self._fingers[name] = ("robot/gripper/" + finger.body, 0.5 * np.add(finger.lower, finger.upper), start + 0.5 * size)
            start[0] += np.ceil(size[0] / spacing + 4) * spacing
        return list(self._fingers)

    def add_camera(self, name, position, target, fovy=45.0, up=(0.0, 0.0, 1.0), on_gripper=False):
        """A camera at ``position`` looking at ``target``, in the frame of the environment or, with ``on_gripper``, in the
        grasp frame, so that it does not depend on the type of the gripper. ``fovy`` is the vertical field of view in degrees."""
        position, target = np.asarray(position, float), np.asarray(target, float)
        back = (position - target) / np.linalg.norm(position - target)
        right = np.cross(up, back)
        right /= np.linalg.norm(right)
        matrix = np.column_stack((right, np.cross(back, right), back))
        body = self.spec.worldbody
        if on_gripper:
            body = self.spec.body("robot/gripper/" + self.gripper.root)
            turn = rotation((0, 0, 1), self.gripper.grasp_angle)
            position, matrix = self.gripper.grasp_position + turn @ position, turn @ matrix
        quaternion = np.zeros(4)
        mujoco.mju_mat2Quat(quaternion, matrix.ravel())
        body.add_camera(name=name, pos=position, quat=quaternion, fovy=fovy)
        self._cameras.append(name)

    def build(self, interval=None):
        """``interval`` is the time after which the motion and the forces are exchanged, by default 10 ms for a liquid, 4 ms
        for a granular material and 2 ms for a soft body. With a longer one, a light tool which is pushed into sand begins to oscillate."""
        if interval is None:
            description = self.scene._description
            interval = 0.002 if description.has_soft_body else 0.004 if description.is_granular else 0.01
        return RobotSimulation(self, interval)


class RobotSimulation:
    """Created by :meth:`Cell.build`. ``liquid`` is the :class:`hyle.Simulation`, ``model`` and ``data`` are those of MuJoCo,
    the latter a list with one entry for each environment."""

    def __init__(self, cell, interval):
        self.cell = cell
        self.objects, self.cameras = list(cell._objects), list(cell._cameras)
        self.arm_joints = list(cell._joints)
        if not self.objects and not cell._fingers:
            raise Error("there is no object which can be moved by the robot, and the fingers do not touch the liquid")
        self.model = cell.spec.compile()
        self.substeps = max(1, round(interval / self.model.opt.timestep))
        self.interval = self.substeps * self.model.opt.timestep
        cell.scene._description.has_forces = True
        self.liquid = cell.scene.build()
        self.num_envs = self.liquid.num_envs
        self.data = [mujoco.MjData(self.model) for _ in range(self.num_envs)]
        self.is_soft = cell.scene._description.has_soft_body
        self.has_medium = "fluid" in self.liquid._simulation.body_names
        #: The particles of the liquid, the granular material or, if there is no liquid, of the soft body
        self.particles = self.liquid.medium if self.has_medium else self.liquid.soft
        #: The number of those of a soft body in a liquid, which are added to the others for drawing
        self.soft_particles = self.liquid.soft.particles_per_env if self.is_soft and self.has_medium else 0
        self.particle_color = drawing.SOFT if not self.has_medium else drawing.SAND if self.liquid.is_granular else drawing.WATER
        self._renderer = None
        self._pool = ThreadPoolExecutor(min(self.num_envs, os.cpu_count() or 1, 32))

        model = self.model
        joints = [model.joint("robot/" + name) for name in cell._joints]
        self._qpos = np.array([joint.qposadr[0] for joint in joints])
        self._qvel = np.array([joint.dofadr[0] for joint in joints])
        self._range = np.array([joint.range if joint.limited[0] else (-np.inf, np.inf) for joint in joints])
        self._ctrl = np.array([model.actuator("robot/" + name).id for name in cell._actuators])
        self._grip = model.actuator("robot/gripper/" + cell._grip).id
        model.actuator_gainprm[self._grip] *= cell.gripper.stiffness
        model.actuator_biasprm[self._grip] *= cell.gripper.stiffness
        self._site = model.site("robot/gripper/grasp").id
        self._body = np.array([model.body(name).id for name in self.objects])
        # Objects and fingers in the liquid: the index there, the initial center, the body of MuJoCo and the center in its frame
        coupled = [(name, center, name, np.zeros(3)) for name, center in cell._objects.items()]
        coupled += [(name, center, body, offset) for name, (body, offset, center) in cell._fingers.items()]
        self._solid = np.array([self.liquid.solid_names.index(name) for name, _, _, _ in coupled])
        self._center = np.array([center for _, center, _, _ in coupled])
        self._coupled_body = np.array([model.body(body).id for _, _, body, _ in coupled])
        self._offset = np.array([offset for _, _, _, offset in coupled])
        self._home = np.array(cell.arm.home, float)
        self._open, self._closed = cell.gripper.open, cell.gripper.closed
        initial = self.data[0]
        initial.qpos[self._qpos] = self._home
        initial.ctrl[self._ctrl] = self._home
        initial.ctrl[self._grip] = self._open
        mujoco.mj_step(model, initial, round(1.0 / model.opt.timestep))  # the gripper opens
        fingers = [k for k in range(model.njnt) if model.joint(k).name.startswith("robot/gripper/")]
        opened = {model.jnt_qposadr[k]: initial.qpos[model.jnt_qposadr[k]] for k in fingers}
        mujoco.mj_resetData(model, initial)
        for address, value in opened.items():  # of hinges and sliders, which are the joints of grippers
            initial.qpos[address] = value
        initial.qpos[self._qpos] = self._home
        initial.ctrl[self._ctrl] = self._home
        initial.ctrl[self._grip] = self._open
        mujoco.mj_forward(model, initial)
        self._state = np.empty(mujoco.mj_stateSize(model, mujoco.mjtState.mjSTATE_INTEGRATION))
        mujoco.mj_getState(model, initial, self._state, mujoco.mjtState.mjSTATE_INTEGRATION)
        self._restore(range(self.num_envs))

    def _restore(self, envs):
        for env in envs:
            mujoco.mj_setState(self.model, self.data[env], self._state, mujoco.mjtState.mjSTATE_INTEGRATION)
            mujoco.mj_forward(self.model, self.data[env])
        self._place_solids(envs)

    def _solid_poses(self, data):
        """Centers and rotations of the objects and the fingers in the liquid"""
        matrices = data.xmat[self._coupled_body].reshape(-1, 3, 3).copy()
        return data.xpos[self._coupled_body] + np.einsum("kij,kj->ki", matrices, self._offset), matrices

    def _place_solids(self, envs):
        """Without a motion between the positions before and after"""
        translations, rotations = self.liquid.translations.numpy(), self.liquid.rotations.numpy()
        for env in envs:
            positions, rotations[env, self._solid] = self._solid_poses(self.data[env])
            translations[env, self._solid] = positions - self._center
        self.liquid.translations.assign(translations)
        self.liquid.rotations.assign(rotations)

    def reset(self, envs=None):
        envs = list(range(self.num_envs)) if envs is None else np.atleast_1d(envs).tolist()
        self.liquid.reset(envs)
        self._restore(envs)

    # ------ control ------
    def set_joint_targets(self, positions):
        """(environments, joints of the arm), in radian"""
        for data, target in zip(self.data, np.broadcast_to(positions, (self.num_envs, len(self._ctrl)))):
            data.ctrl[self._ctrl] = target

    def set_gripper(self, closing):
        """0 is open and 1 closed, one value or one for each environment."""
        for data, value in zip(self.data, np.broadcast_to(closing, self.num_envs)):
            data.ctrl[self._grip] = self._open + value * (self._closed - self._open)

    def set_joint_positions(self, positions, envs=None):
        """Put the arms in this position at rest, and keep them there. Not to be used when an object is grasped."""
        positions = np.broadcast_to(positions, (self.num_envs, len(self._ctrl)))
        envs = list(range(self.num_envs)) if envs is None else np.atleast_1d(envs).tolist()
        for env in envs:
            data = self.data[env]
            data.qpos[self._qpos] = data.ctrl[self._ctrl] = positions[env]
            data.qvel[self._qvel] = 0.0
            mujoco.mj_forward(self.model, data)
        self._place_solids(envs)

    def inverse_kinematics(self, positions, rotations, start=None):
        """Joint positions for given poses of the grasp frame, whose z axis is the direction of the approach
        and whose y axis is that in which the fingers move. Returns them and the remaining errors (m + rad)."""
        positions = np.broadcast_to(positions, (self.num_envs, 3))
        rotations = np.broadcast_to(rotations, (self.num_envs, 3, 3))
        start = self.joint_targets if start is None else np.broadcast_to(start, (self.num_envs, len(self._ctrl)))
        solutions = list(self._pool.map(lambda env: self._solve(mujoco.MjData(self.model), positions[env], rotations[env], start[env]),
                                        range(self.num_envs)))
        return np.array([joints for joints, _ in solutions]), np.array([size for _, size in solutions])

    def inverse_kinematics_path(self, positions, rotations, starts=16, tolerance=1.0e-3, largest_change=0.3):
        """Joint positions, (times, environments, joints), for a path of the grasp frame, (times, environments, 3) and (..., 3, 3).

        The first pose can often be reached in several ways, of which some run into the limits of the joints later.
        The path is tried from ``starts`` positions around the home of the arm, and that with the slowest joints is taken,
        of those on which the links of the arm do not touch anything. The gripper, which has to touch objects, is not checked.
        :class:`UnreachableError` is raised if there is none, or none without a change of a joint by more than
        ``largest_change`` from one time to the next."""
        positions, rotations = np.asarray(positions, float), np.asarray(rotations, float)
        offsets = np.random.default_rng(0).uniform(-1.0, 1.0, (starts, len(self._home)))
        offsets[0] = 0.0

        def solve(env):
            data, best, smallest, reached, collision = mujoco.MjData(self.model), None, largest_change, 0, None
            for offset in offsets:
                joints, path = np.clip(self._home + offset, self._range[:, 0], self._range[:, 1]), []
                for position, matrix in zip(positions[:, env], rotations[:, env]):
                    joints, error = self._solve(data, position, matrix, joints)
                    if error > tolerance:
                        break
                    path.append(joints)
                reached = max(reached, len(path))
                if len(path) == len(positions):
                    change = np.abs(np.diff(path, axis=0)).max() if len(path) > 1 else 0.0
                    if change < smallest:
                        touched = self._find_collision(data, path)
                        if touched is None:
                            best, smallest = path, change
                        collision = collision or touched
            return best, reached, collision

        solutions = list(self._pool.map(solve, range(self.num_envs)))
        failed = [env for env, (path, _, _) in enumerate(solutions) if path is None]
        if failed:
            raise UnreachableError("the robot can not follow the path in " + ", ".join(
                f"environment {env}, it reached {solutions[env][1]} of {len(positions)} poses" +
                (f" and {solutions[env][2]}" if solutions[env][2] else "") for env in failed), failed)
        return np.stack([path for path, _, _ in solutions], axis=1)

    def _find_collision(self, data, path):
        """A text with the first contact of a link of the arm with anything else, for objects at their initial places, or None"""
        for joints in path:
            data.qpos[self._qpos] = joints
            mujoco.mj_kinematics(self.model, data)
            mujoco.mj_comPos(self.model, data)
            mujoco.mj_collision(self.model, data)
            for contact in data.contact:
                names = [self.model.body(self.model.geom_bodyid[geom]).name for geom in contact.geom]
                if contact.dist < 0.0 and any(name.startswith("robot/") and not name.startswith("robot/gripper/") for name in names):
                    return f"{names[0]} touches {names[1]}"
        return None

    def _solve(self, data, position, matrix, joints, tolerance=1.0e-4, iterations=100):
        joints = np.array(joints, float)
        jacobian = np.zeros((6, self.model.nv))
        for iteration in range(iterations + 1):
            data.qpos[self._qpos] = joints
            mujoco.mj_kinematics(self.model, data)
            mujoco.mj_comPos(self.model, data)
            error = np.concatenate((position - data.site_xpos[self._site],
                                    _rotation_vector(matrix @ data.site_xmat[self._site].reshape(3, 3).T)))
            size = np.linalg.norm(error[:3]) + np.linalg.norm(error[3:])
            if size < tolerance or iteration == iterations:
                return joints, size
            mujoco.mj_jacSite(self.model, data, jacobian[:3], jacobian[3:], self._site)
            part = jacobian[:, self._qvel]
            change = part.T @ np.linalg.solve(part @ part.T + 1.0e-4 * np.eye(6), error)
            change *= min(1.0, 0.3 / np.abs(change).max())
            joints = np.clip(joints + change, self._range[:, 0], self._range[:, 1])

    # ------ simulation ------
    def step(self, duration=None):
        """Advance the robots and the liquid by a multiple of ``interval``, which is the default."""
        for _ in range(1 if duration is None else max(1, round(duration / self.interval))):
            self._exchange()

    def _exchange(self):
        liquid, solid = self.liquid, self._solid
        names = ["forces", "torques"] * self.has_medium + ["soft_forces", "soft_torques"] * self.is_soft
        values = [getattr(liquid, name).numpy()[:, solid] for name in names]
        forces, torques = sum(values[0::2]), sum(values[1::2])
        positions = self._center + liquid.translations.numpy()[:, solid]
        rotations = liquid.rotations.numpy()[:, solid].astype(float)

        def advance(env):
            data = self.data[env]
            centers, _ = self._solid_poses(data)
            for k, body in enumerate(self._coupled_body):  # moved from the center to the mass center
                arm = centers[k] - data.xipos[body]
                data.xfrc_applied[body] = np.concatenate((forces[env, k], torques[env, k] + np.cross(arm, forces[env, k])))
            mujoco.mj_step(self.model, data, self.substeps)
            mujoco.mj_kinematics(self.model, data)  # the positions at the end of the step
            return self._solid_poses(data)

        targets = list(self._pool.map(advance, range(self.num_envs)))
        velocities, angular_velocities = liquid.velocities.numpy(), liquid.angular_velocities.numpy()
        for env, (position, matrix) in enumerate(targets):
            velocities[env, solid] = (position - positions[env]) / self.interval
            for k, index in enumerate(solid):
                angular_velocities[env, index] = _rotation_vector(matrix[k] @ rotations[env, k].T) / self.interval
        liquid.velocities.assign(velocities)
        liquid.angular_velocities.assign(angular_velocities)
        liquid.step(self.interval)

    # ------ observation, with the environments as the first index ------
    @property
    def joint_positions(self):
        return np.array([data.qpos[self._qpos] for data in self.data])

    @property
    def joint_limits(self):
        """(joints of the arm, 2)"""
        return self._range

    @property
    def torque_limits(self):
        """Of the actuators of the arm, infinite if there are none"""
        limited = self.model.actuator_forcelimited[self._ctrl].astype(bool)
        return np.where(limited, self.model.actuator_forcerange[self._ctrl, 1], np.inf)

    @property
    def joint_velocities(self):
        return np.array([data.qvel[self._qvel] for data in self.data])

    @property
    def joint_targets(self):
        return np.array([data.ctrl[self._ctrl] for data in self.data])

    @property
    def joint_torques(self):
        """Of the actuators, without those which compensate the weight of the robot"""
        return np.array([data.qfrc_actuator[self._qvel] for data in self.data])

    @property
    def gripper_closing(self):
        """Measured, 0 is open and 1 closed. It does not reach 1 if there is an object between the fingers."""
        stiffness = -self.model.actuator_biasprm[self._grip, 1]
        gain = self.model.actuator_gainprm[self._grip, 0]
        length = np.array([data.actuator_length[self._grip] for data in self.data])
        return (length * stiffness / gain - self._open) / (self._closed - self._open)

    def contacts(self, env):
        """Pairs of bodies in contact and the normal force between them, as a dictionary"""
        data, pairs, force = self.data[env], {}, np.zeros(6)
        for k in range(data.ncon):
            names = sorted(self.model.body(self.model.geom_bodyid[geom]).name for geom in data.contact[k].geom)
            mujoco.mj_contactForce(self.model, data, k, force)
            pairs[tuple(names)] = pairs.get(tuple(names), 0.0) + float(force[0])
        return pairs

    def grasp_pose(self):
        """Position and rotation matrix of the grasp frame"""
        return (np.array([data.site_xpos[self._site] for data in self.data]),
                np.array([data.site_xmat[self._site].reshape(3, 3) for data in self.data]))

    def object_pose(self, name):
        """Position of the center and rotation matrix from the initial orientation, as computed by MuJoCo"""
        body = self._body[self.objects.index(name)]
        return (np.array([data.xpos[body] for data in self.data]),
                np.array([data.xmat[body].reshape(3, 3) for data in self.data]))

    def snapshot(self, env=0):
        """What is needed to draw the environment later, see :func:`hyle.drawing.draw`: the positions of the joints and of the liquid"""
        positions = self.particles.ordered("Position").numpy()[env]
        if "Active" in self.particles.names:
            positions = positions[self.particles.ordered("Active").numpy()[env] > 0]
        if self.soft_particles:
            positions = np.concatenate((positions, self.liquid.soft.ordered("Position").numpy()[env]))
        return self.data[env].qpos.copy(), positions.astype(np.float32)

    def render(self, env=0, camera=None, width=640, height=480):
        """An image (height, width, 3) of the robot, the objects and the particles of the liquid, which are drawn as spheres.

        ``camera`` is the name of a camera in the model or a ``mujoco.MjvCamera``. Without a display, the environment
        variable MUJOCO_GL has to be egl."""
        if self._renderer is None or (self._renderer.width, self._renderer.height) != (width, height):
            if self._renderer is not None:
                self._renderer.close()
            self._renderer = drawing.create_renderer(self.model, self.particles.particles_per_env + self.soft_particles, width, height)
        return drawing.draw(self._renderer, self.model, self.data[env], self.snapshot(env)[1], self.liquid.spacing, camera, self.particle_color,
                            self.soft_particles)
