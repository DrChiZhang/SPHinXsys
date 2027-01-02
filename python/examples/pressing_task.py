"""The pressing task of robot_soft.py and record_episodes.py: a robot takes a probe and presses it into a soft pad."""
import sys
from dataclasses import dataclass

import numpy as np

import hyle
from hyle import robot
from gripping_task import follow
from pouring_task import find_phases

DP = 0.0025  # m, distance of the particles
WALL = 4 * DP
PAD, HEIGHT, PAD_CENTER = 0.08, 0.03, -0.08  # m, side, height and position along y
MODULUS, DENSITY, POISSON, FRICTION = 2.0e4, 1000.0, 0.45, 0.5  # of the pad, as soft tissue
RADIUS, TIP, FLANGE, HANDLE, GRASP = 0.010, 0.045, 0.008, 0.055, 0.035  # m, of the probe with a round tip, and the height of the grasp above the flange
STAND_CENTER, STAND = 0.13, 0.065  # along y, and its height

LIFTED, WANTED, TOLERANCE, HOLDING, OFFSET, FORCE_LIMIT = 0.02, 0.010, 0.002, 0.3, 0.010, 15.0
SUCCESS_CRITERIA = (f"the probe was pressed {WANTED} m +- {TOLERANCE} m into the pad for at least {HOLDING} s without interruption, not more than "
                    f"{OFFSET} m from its center, never deeper and never with more than {FORCE_LIMIT} N; at the end of the episode, "
                    "it does not touch the pad and is held by both fingers")
PHASE_RULES = {"grasp": "first time both fingers are in contact with the probe", "lift": f"after that, the probe is {LIFTED} m above its place",
               "press": "after that, the pad acts on the probe with more than 0.05 N",
               "retreat": "after that, the probe does not touch the pad"}
FAILURE_RULES = {"no_touch": "the gripper never touched the probe", "touched_no_lift": f"the probe was never lifted by {LIFTED} m",
                 "dropped": "the probe was lifted, but is not held by both fingers at the end", "no_contact": "the probe never touched the pad",
                 "too_strong": "the probe was pressed deeper than allowed or with too large a force",
                 "wrong_place": "the probe was too far from the center of the pad", "too_shallow": "the depth was not reached, or not long enough",
                 "held_until_timeout": "the probe touches the pad at the end"}


@dataclass
class Parameters:
    """Of the motion, one array with a value for each environment."""
    depth: np.ndarray  # m, commanded, below the surface of the pad
    along: np.ndarray  # m, position from the center of the pad along x
    across: np.ndarray  # m, and along y
    holding: np.ndarray  # s

    @staticmethod
    def sample(seeds):
        """Depends only on the seed of each environment."""
        values = []
        for seed in seeds:
            random = np.random.default_rng(seed)
            depth, holding, kind = random.uniform(0.0095, 0.0115), random.uniform(0.6, 1.0), random.random()
            x, y = random.uniform(-0.005, 0.005, 2)
            if kind < 0.3:
                depth = random.choice([random.uniform(0.003, 0.006), random.uniform(0.014, 0.017)])
            elif kind < 0.45:
                x = random.choice([-1, 1]) * random.uniform(0.015, 0.02)
            values.append((depth, x, y, holding))
        return Parameters(*np.array(values).T)


class PressingTask:
    name = "pressing"
    instruction = f"take the orange probe and press it {1000 * WANTED:.0f} mm into the center of the soft pad"
    duration = 8.6  # s
    module = sys.modules[__name__]  # with the parameters and the evaluation

    def __init__(self, arm="panda", gripper="panda_hand", num_envs=4):
        self.num_envs = num_envs
        scene = hyle.Scene(lower=(-0.06, -0.14, -WALL), upper=(0.06, 0.18, 0.20), spacing=DP, num_envs=num_envs)
        half = PAD / 2
        lower, upper = (-half, PAD_CENTER - half, 0), (half, PAD_CENTER + half, HEIGHT)
        scene.set_soft(hyle.box(lower, upper), MODULUS, DENSITY, POISSON, FRICTION, fixed=hyle.box(lower, (*upper[:2], DP)))
        cell = robot.Cell(scene, arm, gripper, base=(-0.55, 0.0, 0.0))
        cell.add_object("tray", [robot.Box((-0.06, -0.14, -WALL), (0.06, -0.02, 0.0))])
        cell.add_object("table", [robot.Box((-0.12, -0.20, -0.03), (0.12, 0.20, -WALL))], liquid=False)
        y, z = STAND_CENTER, STAND
        cell.add_object("stand", [robot.Box((side - 0.005, y - 0.02, -WALL), (side + 0.005, y + 0.02, z)) for side in (-0.018, 0.018)], liquid=False)
        cell.add_object("probe", [robot.Sphere((0, y, z - TIP + RADIUS), RADIUS), robot.Cylinder((0, y, z - TIP + RADIUS), (0, y, z), RADIUS),
                                  robot.Box((-0.02, y - 0.015, z), (0.02, y + 0.015, z + FLANGE)),
                                  robot.Box((-0.01, y - 0.0075, z + FLANGE), (0.01, y + 0.0075, z + FLANGE + HANDLE))],
                        mass=0.08, color=(0.9, 0.5, 0.2, 1.0))
        cell.add_camera("front", (0.45, -0.35, 0.35), (0.0, 0.0, 0.04))
        cell.add_camera("wrist", (-0.12, 0.0, -0.06), (0.0, 0.0, 0.06), fovy=70.0, up=(1, 0, 0), on_gripper=True)
        self.simulation = cell.build()
        self.center = self.simulation.object_pose("probe")[0][0]
        self.tip = np.array([0.0, y, z - TIP]) - self.center
        self._height = TIP + FLANGE + GRASP  # of the grasp above the tip
        self._probe = self.simulation.liquid.solid_names.index("probe")

    def target(self, t, parameters):
        """Pose of the gripper and its control"""
        p, positions, bottom = parameters, np.empty((self.num_envs, 3)), STAND - TIP
        for env in range(self.num_envs):
            x, y, depth, end = p.along[env], PAD_CENTER + p.across[env], HEIGHT - p.depth[env], 5.4 + p.holding[env]
            # Time, position along x and y, height of the tip
            keys = [(0.2, 0, STAND_CENTER, bottom + 0.07), (1.2, 0, STAND_CENTER, bottom), (1.9, 0, STAND_CENTER, bottom),
                    (2.7, 0, STAND_CENTER, HEIGHT + 0.03), (4.0, x, y, HEIGHT + 0.03), (4.5, x, y, HEIGHT + 0.005), (5.4, x, y, depth), (end, x, y, depth),
                    (end + 0.9, x, y, HEIGHT + 0.03)]
            positions[env] = follow(keys, t)
        positions[:, 2] += self._height
        return positions, np.broadcast_to(np.diag([1.0, -1.0, -1.0]), (self.num_envs, 3, 3)), float(t > 1.4)

    def state(self):
        """Quantities which are only known in the simulation, one dictionary for each environment"""
        simulation, states = self.simulation, []
        positions, matrices = simulation.object_pose("probe")
        forces = simulation.liquid.soft_forces.numpy()[:, self._probe]
        for env in range(self.num_envs):
            tip = positions[env] + matrices[env] @ self.tip
            sides = {side for pair in simulation.contacts(env) if "probe" in pair for name in pair if "gripper/" in name
                     for side in ("left", "right") if side in name}
            states.append({"time_s": float(simulation.data[env].time), "lift_height_m": float(positions[env, 2] - self.center[2]),
                           "tip_position_m": [float(value) for value in tip], "depth_m": float(HEIGHT - tip[2]),
                           "offset_m": float(np.hypot(tip[0], tip[1] - PAD_CENTER)), "fingers_in_contact": len(sides),
                           "pad_force_on_probe_N": [float(value) for value in forces[env]]})
        return states


def evaluate(states):
    """The outcome of an episode from the states at all of its steps"""
    force = [float(np.linalg.norm(state["pad_force_on_probe_N"])) for state in states]
    pressing = [state for state, value in zip(states, force) if value > 0.05]
    depth, longest, since = max([state["depth_m"] for state in pressing], default=0.0), 0.0, None
    for state, value in zip(states, force):
        inside = value > 0.05 and abs(state["depth_m"] - WANTED) <= TOLERANCE and state["offset_m"] <= OFFSET
        since = None if not inside else state["time_s"] if since is None else since
        longest = max(longest, state["time_s"] - since if inside else 0.0)
    touched, held = any(state["fingers_in_contact"] for state in states), states[-1]["fingers_in_contact"] == 2
    lifted = max(state["lift_height_m"] for state in states) >= LIFTED
    offset = max([state["offset_m"] for state in pressing], default=None)
    failure = ("no_touch" if not touched else "touched_no_lift" if not lifted else "dropped" if not held else "no_contact" if not pressing else
               "too_strong" if depth > WANTED + TOLERANCE or max(force) > FORCE_LIMIT else "wrong_place" if offset > OFFSET else
               "too_shallow" if longest < HOLDING else "held_until_timeout" if force[-1] > 0.05 else None)
    return {"success": failure is None, "failure_type": failure,
            "milestones": {"touched": touched, "grasped": any(state["fingers_in_contact"] == 2 for state in states), "lifted": lifted,
                           "pressed": bool(pressing), "depth_held": longest >= HOLDING},
            "metrics": {"largest_depth_m": depth, "largest_force_N": max(force), "offset_from_center_m": offset if pressing else -1.0,
                        "time_in_tolerance_s": longest}}


def phases(states):
    """The segments of an episode by ``PHASE_RULES``"""
    def force(state):
        return np.linalg.norm(state["pad_force_on_probe_N"])
    conditions = {"grasp": lambda state: state["fingers_in_contact"] == 2, "lift": lambda state: state["lift_height_m"] >= LIFTED,
                  "press": lambda state: force(state) > 0.05, "retreat": lambda state: force(state) == 0.0}
    return find_phases(states, conditions, "pressing_rules_v1", PHASE_RULES)
