"""The task of robot_pouring.py and record_episodes.py: a robot grasps a cup of water and pours it into a bowl."""
import sys
from dataclasses import dataclass

import numpy as np

import hyle
from hyle import robot

DP = 0.003  # m, distance of the particles
WALL = 4 * DP
CUP_WIDTH, CUP_HEIGHT, WATER_HEIGHT = 0.045, 0.084, 0.060  # in the cup, which has a square cross section
STAND = 0.042  # height, so that the last link of the arm does not touch the table
BASE = STAND + WALL
BOWL_CENTER, BOWL_WIDTH, BOWL_HEIGHT = -0.23, 0.108, 0.048  # leaves space for the hand, which is 0.2 wide
TILT = np.radians(125)
POUR_START = 4.2  # s

# the definition of the success and of the phases, used at the end of an episode
SUCCESS_IN_BOWL = 0.85  # fraction of the water
LIFTED = 0.04  # m, height of the cup above its place
TRANSPORTED = 0.05  # m, horizontal distance from its place
POURING = np.radians(10)  # tilt of the cup
SUCCESS_CRITERIA = (f"at the end of the episode, at least {SUCCESS_IN_BOWL:.0%} of the water is in the bowl, and the cup is "
                    "held by both fingers (one check, no consecutive frames)")
PHASE_RULES = {"grasp": "first time both fingers are in contact with the cup",
               "lift": f"after that, the cup is {LIFTED} m above its place",
               "transport": f"after that, the cup is moved horizontally by {TRANSPORTED} m",
               "pour": f"after that, the cup is tilted by more than {np.degrees(POURING):.0f} degrees"}
FAILURE_RULES = {"no_touch": "the gripper never touched the cup", "touched_no_lift": f"the cup was never lifted by {LIFTED} m",
                 "dropped": "the cup was lifted, but is not held by both fingers at the end",
                 "held_until_timeout": "the cup is held, and there is more water left in the cup than beside the bowl",
                 "spilled": "the cup is held, and more water is beside the bowl than left in the cup"}


@dataclass
class Parameters:
    """Of the motion, one array with a value for each environment."""
    speed: np.ndarray  # rad/s, of the rotation of the cup
    shift: np.ndarray  # m, of the edge of the cup from the center of the bowl
    depth: np.ndarray  # m, by which the gripper stops before the best grasp

    @staticmethod
    def sample(seeds):
        """Most of them succeed. Depends only on the seed of each environment."""
        values = []
        for seed in seeds:
            random = np.random.default_rng(seed)
            speed, shift, depth, kind = random.uniform(0.8, 1.6), random.uniform(-0.01, 0.015), random.uniform(0, 0.008), random.random()
            if kind < 0.15:
                depth = random.uniform(0.045, 0.07)  # closes the fingers before the cup
            elif kind < 0.4:
                shift = random.choice([-1, 1]) * random.uniform(0.05, 0.07)  # misses a part of the bowl
            values.append((speed, shift, depth))
        return Parameters(*np.array(values).T)


def smooth(value):
    value = np.clip(value, 0.0, 1.0)
    return value * value * (3 - 2 * value)


class PouringTask:
    name = "pouring"
    instruction = "pick up the orange cup and pour the water into the blue bowl"
    duration = 8.4  # s
    module = sys.modules[__name__]  # with the parameters and the evaluation

    def __init__(self, arm="panda", gripper="panda_hand", num_envs=4):
        self.num_envs = num_envs
        half = CUP_WIDTH / 2
        scene = hyle.Scene(lower=(-0.15, -0.39, -WALL - 12 * DP), upper=(0.15, 0.15, 0.36), spacing=DP, num_envs=num_envs)
        scene.set_fluid(hyle.box((-half, -half, BASE), (half, half, BASE + WATER_HEIGHT)),
                        density=1000.0, max_speed=1.5, viscosity=1.0e-3)
        # removes water which falls from the table
        scene.add_outlet((-0.15, -0.39, -WALL - 12 * DP), (0.15, 0.15, -WALL - 4 * DP))
        cell = robot.Cell(scene, arm, gripper, base=(-0.6, -0.05, 0.0))
        cell.add_object("table", [robot.Box((-0.12, -0.36, -WALL), (0.12, 0.10, 0.0))])
        cell.add_object("stand", [robot.Box((-0.045, -0.045, 0.0), (0.045, 0.045, STAND))], liquid=False)
        side = BOWL_WIDTH / 2
        cell.add_object("bowl", robot.open_box((-side, BOWL_CENTER - side, WALL), (side, BOWL_CENTER + side, WALL + BOWL_HEIGHT), WALL),
                        color=(0.3, 0.5, 0.8, 1.0))
        cell.add_object("cup", robot.open_box((-half, -half, BASE), (half, half, BASE + CUP_HEIGHT), WALL), mass=0.15,
                        color=(0.9, 0.5, 0.2, 1.0))
        cell.add_camera("front", (0.55, -0.55, 0.42), (-0.05, -0.12, 0.1))
        # above the hand when it approaches from the side
        cell.add_camera("wrist", (-0.11, 0.0, -0.10), (0.0, 0.0, 0.03), fovy=60.0, up=(-1, 0, 0), on_gripper=True)
        self.simulation = cell.build()
        self.center = self.simulation.object_pose("cup")[0][0]
        self.lip = np.array([0.0, -half, BASE + CUP_HEIGHT]) - self.center  # the edge over which the water flows
        self._cup = self.simulation.liquid.solid_names.index("cup")

    def plan(self, t, parameters):
        """Position and tilt of the cup, distance of the gripper from the grasp and its control (0 open, 1 closed)"""
        lip_target = np.zeros((self.num_envs, 3)) + (0.0, BOWL_CENTER, 0.19)
        lip_target[:, 1] += parameters.shift
        start = self.center + (0, 0, 0.13)
        position = np.tile(self.center, (self.num_envs, 1))
        position += smooth((t - 1.6) / 1.2) * (start - self.center)
        position += smooth((t - 2.6) / 1.6) * (lip_target - self.lip - start)
        tilt = TILT * smooth((t - POUR_START) * parameters.speed / TILT / 1.5)
        for env in range(self.num_envs):  # rotates about the lip
            position[env] += self.lip - robot.rotation((1, 0, 0), tilt[env]) @ self.lip
        return position, tilt, 0.12 * (1 - smooth(t / 1.0)) + parameters.depth, float(t > 1.1)

    def target(self, t, parameters):
        """Pose of the gripper and its control"""
        position, tilt, distance, closing = self.plan(t, parameters)
        rotations = np.array([robot.rotation((1, 0, 0), value) for value in tilt])
        offset = np.array([0.0, 0.0, STAND + 0.055]) - self.center  # of the grasp, in the frame of the cup
        grasp = position + rotations @ offset - distance[:, None] * np.array([1.0, 0, 0])
        side = np.array([[0, 0, 1], [0, 1, 0], [-1, 0, 0]], float)  # approach along x, fingers move along y
        return grasp, rotations @ side, closing

    def state(self):
        """Quantities which are only known in the simulation, one dictionary for each environment"""
        simulation, liquid = self.simulation, self.simulation.liquid
        positions, matrices = simulation.object_pose("cup")
        water, active = liquid.fluid.ordered("Position").numpy(), liquid.fluid.ordered("Active").numpy() > 0
        forces = liquid.forces.numpy()[:, self._cup]
        half, side, states = CUP_WIDTH / 2, BOWL_WIDTH / 2, []
        for env in range(self.num_envs):
            local = (water[env] - positions[env]) @ matrices[env] + self.center
            in_cup = (np.abs(local[:, :2]) < half).all(axis=1) & (local[:, 2] > BASE) & (local[:, 2] < BASE + CUP_HEIGHT)
            in_bowl = ((np.abs(water[env, :, 0]) < side) & (np.abs(water[env, :, 1] - BOWL_CENTER) < side)
                       & (water[env, :, 2] > WALL) & (water[env, :, 2] < WALL + BOWL_HEIGHT))
            contacts = simulation.contacts(env)
            # the last parts of a gripper touch the cup, those on both sides are needed to hold it
            fingers = {pair[pair[0] == "cup"] for pair in contacts if "cup" in pair and any("gripper/" in name for name in pair)}
            sides = {side for side in ("left", "right") for name in fingers if side in name}
            states.append({
                "lift_height_m": float(positions[env, 2] - self.center[2]),
                "horizontal_distance_m": float(np.linalg.norm(positions[env, :2] - self.center[:2])),
                "tilt_rad": float(np.arccos(np.clip(matrices[env, 2, 2], -1, 1))),
                "water_in_bowl": float((in_bowl & active[env]).mean()), "water_in_cup": float((in_cup & active[env]).mean()),
                "water_removed": float((~active[env]).mean()), "fingers_in_contact": len(sides),
                "gripper_touches_cup": bool(fingers), "water_force_on_cup_N": [float(value) for value in forces[env]]})
        return states


def evaluate(states):
    """The outcome of an episode from the states at all of its steps"""
    last = states[-1]
    lifted = max(state["lift_height_m"] for state in states) >= LIFTED
    held = last["fingers_in_contact"] == 2 and last["lift_height_m"] >= LIFTED
    outside = 1.0 - last["water_in_bowl"] - last["water_in_cup"]
    touched = any(state["gripper_touches_cup"] for state in states)
    success = held and last["water_in_bowl"] >= SUCCESS_IN_BOWL
    failure = None
    if not success:
        failure = ("no_touch" if not touched else "touched_no_lift" if not lifted else "dropped" if not held else
                   "held_until_timeout" if last["water_in_cup"] > outside else "spilled")
    return {"success": success, "failure_type": failure,
            "milestones": {"touched": touched, "grasped": any(state["fingers_in_contact"] == 2 for state in states), "lifted": lifted,
                           "transported": lifted and max(state["horizontal_distance_m"] for state in states) >= TRANSPORTED,
                           "poured": last["water_in_bowl"] >= 0.5},
            "metrics": {"water_in_bowl": last["water_in_bowl"], "water_in_cup": last["water_in_cup"], "water_outside": outside,
                        "max_tilt_deg": float(np.degrees(max(state["tilt_rad"] for state in states)))}}


def find_phases(states, conditions, version, rules):
    """The segments of an episode. Each phase begins when its condition is fulfilled for the first time after the one before.
    The phases which were not reached are missing."""
    starts, step, reason = [("approach", 0)], 0, None
    for name, condition in conditions.items():
        step = next((k for k in range(step, len(states)) if condition(states[k])), None)
        if step is None:
            reason = f"the condition of '{name}' was not fulfilled, so that the steps remain in the phase before"
            break
        starts.append((name, step))
    ends = [start for _, start in starts[1:]] + [len(states)]
    segments = [{"phase": name, "start": start, "end": end} for (name, start), end in zip(starts, ends) if end > start]
    return {"rules_version": version, "rules": rules, "segments": segments, "unlabeled_reason": reason}


def phases(states):
    """The segments of an episode by ``PHASE_RULES``"""
    conditions = {"grasp": lambda state: state["fingers_in_contact"] == 2, "lift": lambda state: state["lift_height_m"] >= LIFTED,
                  "transport": lambda state: state["horizontal_distance_m"] >= TRANSPORTED, "pour": lambda state: state["tilt_rad"] > POURING}
    return find_phases(states, conditions, "pouring_rules_v1", PHASE_RULES)
