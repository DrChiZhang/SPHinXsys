"""The gripping task of robot_soft.py and record_episodes.py: a robot grips a soft cube and puts it on a plate."""
import sys
from dataclasses import dataclass

import numpy as np

import hyle
from hyle import robot
from pouring_task import find_phases, smooth

DP = 0.0025  # m, distance of the particles
WALL = 4 * DP
SIZE, MODULUS, DENSITY, POISSON, FRICTION = 0.04, 3.0e4, 1000.0, 0.45, 0.6  # of the cube, as firm jelly
WEIGHT = DENSITY * SIZE ** 3 * 9.81  # N
START, PLATE, PLATE_HALF = 0.10, -0.10, 0.045  # along y
GRASP_HEIGHT = 0.02  # m, above the bottom of the cube
OPENINGS = {"panda_hand": 0.080, "robotiq_2f85": 0.085}  # m, distance of the open fingers

LIFTED, TRANSPORTED, ON_PLACE = 0.02, 0.05, 0.015  # m
SUCCESS_CRITERIA = (f"at the end of the episode, the center of the cube is not more than {ON_PLACE} m from that of the plate (horizontally), "
                    "the plate carries at least 90% of its weight, and the fingers do not touch it (one check, no consecutive frames)")
PHASE_RULES = {"grasp": "first time both fingers press the cube with more than 0.1 N",
               "lift": f"after that, the center of the cube is {LIFTED} m above its place",
               "transport": f"after that, the cube is moved horizontally by {TRANSPORTED} m",
               "release": "after that, no finger touches the cube"}
FAILURE_RULES = {"no_touch": "the fingers never pressed the cube", "touched_no_lift": f"the cube was never lifted by {LIFTED} m",
                 "held_until_timeout": "a finger touches the cube at the end",
                 "dropped": f"the cube fell when it was less than {TRANSPORTED} m from its place",
                 "released_offset": "the cube was transported, but is not on its place on the plate"}


def follow(keys, t):
    """Values at the time t between ``keys``, each of them (time, values ...), with a smooth motion"""
    times = np.array([key[0] for key in keys])
    k = int(np.clip(np.searchsorted(times, t) - 1, 0, len(keys) - 2))
    part = smooth((t - times[k]) / (times[k + 1] - times[k]))
    return (1 - part) * np.array(keys[k][1:], float) + part * np.array(keys[k + 1][1:], float)


@dataclass
class Parameters:
    """Of the motion, one array with a value for each environment."""
    gap: np.ndarray  # m, distance to which the fingers are closed
    shift: np.ndarray  # m, of the place of releasing from the center of the plate, along y
    duration: np.ndarray  # s, of the transport

    @staticmethod
    def sample(seeds):
        """Depends only on the seed of each environment."""
        values = []
        for seed in seeds:
            random = np.random.default_rng(seed)
            gap, shift, duration, kind = random.uniform(0.027, 0.033), random.uniform(-0.01, 0.01), random.uniform(1.0, 1.8), random.random()
            if kind < 0.2:
                gap = random.uniform(0.0385, 0.043)  # nearly or not closed
            elif kind < 0.35:
                shift = random.choice([-1, 1]) * random.uniform(0.025, 0.05)
            values.append((gap, shift, duration))
        return Parameters(*np.array(values).T)


class GrippingTask:
    name = "gripping"
    instruction = "pick up the soft cube and put it on the blue plate"
    duration = 8.4  # s
    module = sys.modules[__name__]  # with the parameters and the evaluation

    def __init__(self, arm="panda", gripper="panda_hand", num_envs=4):
        self.num_envs = num_envs
        scene = hyle.Scene(lower=(-0.06, -0.17, -WALL), upper=(0.06, 0.17, 0.25), spacing=DP, num_envs=num_envs)
        half = SIZE / 2
        scene.set_soft(hyle.box((-half, START - half, 0), (half, START + half, SIZE)), MODULUS, DENSITY, POISSON, FRICTION)
        cell = robot.Cell(scene, arm, gripper, base=(-0.55, 0.0, 0.0))
        cell.add_object("table", [robot.Box((-0.06, -0.17, -WALL), (0.06, 0.17, 0.0))])
        cell.add_object("plate", [robot.Box((-PLATE_HALF, PLATE - PLATE_HALF, 0.0), (PLATE_HALF, PLATE + PLATE_HALF, WALL))], color=(0.3, 0.5, 0.8, 1.0))
        self.fingers = cell.add_fingers()
        cell.add_camera("front", (0.45, -0.35, 0.35), (0.0, 0.0, 0.04))
        cell.add_camera("wrist", (-0.12, 0.0, -0.06), (0.0, 0.0, 0.02), fovy=60.0, up=(1, 0, 0), on_gripper=True)
        self.simulation = cell.build()
        self.opening = OPENINGS[gripper]
        names = self.simulation.liquid.solid_names
        self._finger_index, self._plate = [names.index(name) for name in self.fingers], names.index("plate")

    def target(self, t, parameters):
        """Pose of the gripper and its control"""
        p, positions, closing = parameters, np.zeros((self.num_envs, 3)), np.empty(self.num_envs)
        for env in range(self.num_envs):
            place, end = PLATE + p.shift[env], 4.0 + p.duration[env]
            gap, low, down = p.gap[env], GRASP_HEIGHT, GRASP_HEIGHT + WALL
            # Time, position along y, height, distance of the fingers
            keys = [(0.5, START, 0.10, self.opening), (1.6, START, low, self.opening), (1.8, START, low, self.opening), (2.6, START, low, gap),
                    (2.9, START, low, gap), (4.0, START, 0.09, gap), (end, place, 0.09, gap), (end + 1.0, place, down, gap),
                    (end + 1.2, place, down, gap), (end + 1.6, place, down, self.opening), (end + 2.4, place, 0.11, self.opening)]
            positions[env, 1], positions[env, 2], distance = follow(keys, t)
            closing[env] = np.clip(1.0 - distance / self.opening, 0.0, 1.0)  # outside only by rounding
        return positions, np.broadcast_to(np.diag([1.0, -1.0, -1.0]), (self.num_envs, 3, 3)), closing

    def state(self):
        """Quantities which are only known in the simulation, one dictionary for each environment"""
        liquid, states = self.simulation.liquid, []
        positions, forces = liquid.soft.ordered("Position").numpy().mean(axis=1), liquid.soft_forces.numpy()
        gradients = liquid.soft.ordered("DeformationGradient").numpy().astype(float)
        stretches = np.sqrt(np.linalg.eigvalsh(np.swapaxes(gradients, -1, -2) @ gradients)[..., 0])
        for env in range(self.num_envs):
            pressing = [float(np.linalg.norm(forces[env, index])) for index in self._finger_index]
            states.append({"cube_position_m": [float(value) for value in positions[env]], "finger_forces_N": pressing,
                           "plate_load_N": float(-forces[env, self._plate, 2]),
                           "largest_compression": float(1.0 - np.percentile(stretches[env], 1))})
        return states


def evaluate(states):
    """The outcome of an episode from the states at all of its steps"""
    start, last = np.array(states[0]["cube_position_m"]), states[-1]
    moved = [np.linalg.norm(np.array(state["cube_position_m"])[:2] - start[:2]) for state in states]
    touched = any(min(state["finger_forces_N"]) > 0.1 for state in states)
    lifted = any(state["cube_position_m"][2] - start[2] >= LIFTED for state in states)
    offset = float(np.linalg.norm(np.array(last["cube_position_m"])[:2] - (0.0, PLATE)))
    released = max(last["finger_forces_N"]) == 0.0
    success = released and offset <= ON_PLACE and last["plate_load_N"] >= 0.9 * WEIGHT
    failure = None
    if not success:
        failure = ("no_touch" if not touched else "touched_no_lift" if not lifted else "held_until_timeout" if not released else
                   "dropped" if moved[-1] < TRANSPORTED else "released_offset")
    return {"success": bool(success), "failure_type": failure,
            "milestones": {"touched": touched, "grasped": touched, "lifted": lifted, "transported": bool(max(moved) >= TRANSPORTED),
                           "released": bool(touched and released)},
            "metrics": {"offset_from_plate_m": offset, "largest_compression": max(state["largest_compression"] for state in states),
                        "largest_finger_force_N": max(max(state["finger_forces_N"]) for state in states)}}


def phases(states):
    """The segments of an episode by ``PHASE_RULES``"""
    start = np.array(states[0]["cube_position_m"])
    conditions = {"grasp": lambda state: min(state["finger_forces_N"]) > 0.1,
                  "lift": lambda state: state["cube_position_m"][2] - start[2] >= LIFTED,
                  "transport": lambda state: np.linalg.norm(np.array(state["cube_position_m"])[:2] - start[:2]) >= TRANSPORTED,
                  "release": lambda state: max(state["finger_forces_N"]) == 0.0}
    return find_phases(states, conditions, "gripping_rules_v1", PHASE_RULES)
