"""The task of robot_scooping.py and record_episodes.py: a robot grasps a scoop, takes sand from a bin and puts it into a bowl."""
import sys
from dataclasses import dataclass

import numpy as np

import hyle
from hyle import robot
from pouring_task import find_phases, smooth

DP = 0.003  # m, distance of the particles
WALL = 4 * DP
DENSITY = 1600.0  # kg/m^3, of the sand with its pores
BIN_CENTER, BIN_SIZE, BIN_HEIGHT, SAND_HEIGHT = 0.0, (0.120, 0.180), 0.066, 0.054  # size along x and y
BOWL_CENTER, BOWL_SIZE, BOWL_HEIGHT = -0.225, 0.120, 0.045  # along y
STAND_CENTER, STAND = 0.185, 0.084  # along y, and its height
# the scoop is open at the top and at the front, which is its side towards the bowl
SCOOP_SIZE, SCOOP_WALL = (0.048, 0.060, 0.030), 3 * DP
HANDLE, HANDLE_HEIGHT, GRASP_HEIGHT = (0.015, 0.024), 0.090, 0.065  # half width along x, thickness along y, above the bottom
CUTTING_ANGLE = 35.0  # degrees, of the bottom of the scoop when it enters the sand
CAPACITY = DENSITY * float(np.prod(SCOOP_SIZE))  # kg, filled to the edge

SUCCESS_IN_BOWL = 0.5  # of the capacity
LIFTED = 0.03  # m, height of the scoop above its place
HELD_SAND = 0.25  # of the capacity
SUCCESS_CRITERIA = (f"at the end of the episode, the mass of the sand in the bowl is at least {SUCCESS_IN_BOWL:.0%} of the capacity "
                    f"of the scoop ({CAPACITY:.3f} kg), and the scoop is held by both fingers (one check, no consecutive frames)")
PHASE_RULES = {"grasp": "first time both fingers are in contact with the scoop",
               "lift": f"after that, the scoop is {LIFTED} m above its place",
               "dig": "after that, the sand acts on the scoop with more than 0.1 N",
               "transport": f"after that, the scoop contains {HELD_SAND:.0%} of its capacity and its bottom is above the edge of the bin",
               "dump": "after that, the front of the scoop points downwards by more than 30 degrees"}
FAILURE_RULES = {"no_touch": "the gripper never touched the scoop", "touched_no_lift": f"the scoop was never lifted by {LIFTED} m",
                 "dropped": "the scoop was lifted, but is not held by both fingers at the end",
                 "too_little_scooped": f"the scoop never contained {SUCCESS_IN_BOWL:.0%} of its capacity above the edge of the bin",
                 "spilled": "it did, but less reached the bowl"}


@dataclass
class Parameters:
    """Of the motion, one array with a value for each environment."""
    depth: np.ndarray  # m, of the edge of the scoop below the surface of the sand
    length: np.ndarray  # m, of the way through the sand
    duration: np.ndarray  # s, of this way
    shift: np.ndarray  # m, of the place of dumping from the best one, across the bowl

    @staticmethod
    def sample(seeds):
        """Depends only on the seed of each environment."""
        values = []
        for seed in seeds:
            random = np.random.default_rng(seed)
            depth, length, duration, shift = (random.uniform(*limits) for limits in ((0.028, 0.036), (0.04, 0.055), (1.2, 1.8), (-0.01, 0.01)))
            kind = random.random()
            if kind < 0.2:
                depth = random.uniform(0.005, 0.012)  # too flat
            elif kind < 0.35:
                shift = random.choice([-1, 1]) * random.uniform(0.07, 0.09)  # misses a part of the bowl
            values.append((depth, length, duration, shift))
        return Parameters(*np.array(values).T)


class ScoopingTask:
    name = "scooping"
    instruction = "take the orange scoop and put sand from the gray bin into the blue bowl"
    duration = 10.2  # s
    module = sys.modules[__name__]  # with the parameters and the evaluation

    def __init__(self, arm="panda", gripper="panda_hand", num_envs=4):
        self.num_envs = num_envs
        scene = hyle.Scene(lower=(-0.15, -0.36, -WALL - 12 * DP), upper=(0.15, 0.27, 0.36), spacing=DP, num_envs=num_envs)
        (x, y), z = np.array(BIN_SIZE) / 2, WALL  # the bins stand on the table
        scene.set_granular(hyle.box((-x, BIN_CENTER - y, z), (x, BIN_CENTER + y, z + SAND_HEIGHT)),
                           density=DENSITY, friction_angle=32.0, max_speed=1.0)
        scene.add_outlet((-0.15, -0.36, -WALL - 12 * DP), (0.15, 0.27, -WALL - 4 * DP))  # for sand which falls from the table
        cell = robot.Cell(scene, arm, gripper, base=(-0.6, -0.02, 0.0))
        cell.add_object("table", [robot.Box((-0.12, -0.33, -WALL), (0.12, 0.24, 0.0))])
        cell.add_object("bin", robot.open_box((-x, BIN_CENTER - y, z), (x, BIN_CENTER + y, z + BIN_HEIGHT), WALL), color=(0.55, 0.57, 0.6, 1.0))
        half = BOWL_SIZE / 2
        cell.add_object("bowl", robot.open_box((-half, BOWL_CENTER - half, z), (half, BOWL_CENTER + half, z + BOWL_HEIGHT), WALL),
                        color=(0.3, 0.5, 0.8, 1.0))
        cell.add_object("stand", [robot.Box((-0.03, STAND_CENTER - 0.04, 0.0), (0.03, STAND_CENTER + 0.04, STAND))], liquid=False)
        # the scoop, given by the corners of the space in it
        (width, length, height), wall = SCOOP_SIZE, SCOOP_WALL
        x0, x1, y0, y1, z0 = -width / 2, width / 2, STAND_CENTER - length / 2, STAND_CENTER + length / 2, STAND + wall
        (handle, thickness), top = HANDLE, z0 + HANDLE_HEIGHT
        cell.add_object("scoop", [robot.Box((x0 - wall, y0, z0 - wall), (x1 + wall, y1 + wall, z0)),
                                  robot.Box((x0 - wall, y0, z0), (x0, y1 + wall, z0 + height)),
                                  robot.Box((x1, y0, z0), (x1 + wall, y1 + wall, z0 + height)),
                                  robot.Box((x0, y1, z0), (x1, y1 + wall, z0 + height)),
                                  robot.Box((-handle, y1 + wall - thickness, z0 + height), (handle, y1 + wall, top))],
                        mass=0.12, color=(0.9, 0.5, 0.2, 1.0))
        cell.add_camera("front", (0.60, -0.50, 0.50), (-0.03, -0.03, 0.08))
        cell.add_camera("wrist", (-0.10, 0.0, -0.10), (0.0, 0.0, 0.05), fovy=70.0, up=(1, 0, 0), on_gripper=True)
        self.simulation = cell.build()
        self.center = self.simulation.object_pose("scoop")[0][0]
        self.edge = np.array([0.0, y0, z0]) - self.center  # the front edge of the bottom
        self.grasp = np.array([0.0, y1 + wall - thickness / 2, z0 + GRASP_HEIGHT]) - self.center
        self._inner = np.array([(x0, y0, z0), (x1, y1, z0 + height)]) - self.center
        self._surface = z + SAND_HEIGHT
        self._scoop = self.simulation.liquid.solid_names.index("scoop")

    def plan(self, t, parameters):
        """Position of the front edge, angle by which the front points downwards, distance of the gripper, and its control"""
        p = parameters
        start = self.center + self.edge
        above = np.array([0.0, 0.0, self._surface + 0.055])
        bowl = np.array([0.0, BOWL_CENTER, 0.0])
        edge, angle = np.empty((self.num_envs, 3)), np.empty(self.num_envs)
        for env in range(self.num_envs):
            entry = BIN_CENTER + 0.5 * BIN_SIZE[1] - SCOOP_SIZE[1] - 0.005  # the back stays in the bin
            way = p.depth[env] / np.tan(np.radians(CUTTING_ANGLE))  # the scoop cuts into the sand along its bottom
            exit, end = entry - way - p.length[env], 4.6 + p.duration[env]
            out = bowl[1] + 0.02 + p.shift[env]
            # Time, position along y, height, angle in degrees. Sand which is pressed to the bottom of the bin can not get
            # out of the way, so that the scoop is raised while it becomes horizontal. It turns a little between the fingers.
            keys = [(1.5, start[1], start[2], 0), (2.3, start[1], start[2] + 0.06, 0), (3.6, entry + 0.01, self._surface + 0.007, CUTTING_ANGLE),
                    (4.6, entry - way, self._surface - p.depth[env], CUTTING_ANGLE), (end, exit, self._surface - 0.3 * p.depth[env], -30),
                    (end + 1.2, exit, above[2] + 0.03, -30), (end + 2.2, out, above[2] + 0.03, -30), (end + 3.2, out, above[2] + 0.03, 85)]
            times = np.array([key[0] for key in keys])
            k = int(np.clip(np.searchsorted(times, t) - 1, 0, len(keys) - 2))
            part = smooth((t - times[k]) / (times[k + 1] - times[k]))
            values = (1 - part) * np.array(keys[k][1:], float) + part * np.array(keys[k + 1][1:], float)
            edge[env], angle[env] = (0.0, values[0], values[1]), np.radians(values[2])
        return edge, angle, 0.10 * (1 - smooth(t / 1.0)), float(t > 1.1)

    def target(self, t, parameters):
        """Pose of the gripper and its control"""
        edge, angle, distance, closing = self.plan(t, parameters)
        rotations = np.array([robot.rotation((1, 0, 0), value) for value in angle])
        down = np.diag([1.0, -1.0, -1.0])  # approach from above, fingers move along y
        positions = edge + rotations @ (self.grasp - self.edge) + rotations @ np.array([0.0, 0.0, distance])
        return positions, rotations @ down, closing

    def state(self):
        """Quantities which are only known in the simulation, one dictionary for each environment"""
        simulation, liquid = self.simulation, self.simulation.liquid
        positions, matrices = simulation.object_pose("scoop")
        sand, active = liquid.granular.ordered("Position").numpy(), liquid.granular.ordered("Active").numpy() > 0
        forces, mass, half, states = liquid.forces.numpy()[:, self._scoop], DENSITY * DP ** 3, BOWL_SIZE / 2, []
        for env in range(self.num_envs):
            local = (sand[env] - positions[env]) @ matrices[env]
            # also the heap above the edge
            in_scoop = (local > self._inner[0]).all(axis=1) & (local < self._inner[1] + (0, 0, 0.03)).all(axis=1)
            in_bowl = ((np.abs(sand[env, :, 0]) < half) & (np.abs(sand[env, :, 1] - BOWL_CENTER) < half) & (sand[env, :, 2] > WALL)
                       & (sand[env, :, 2] < WALL + BOWL_HEIGHT + 0.02) & ~in_scoop)
            in_bin = (np.abs(sand[env, :, :2] - (0, BIN_CENTER)) < np.array(BIN_SIZE) / 2).all(axis=1) & ~in_scoop & (sand[env, :, 2] > WALL)
            contacts = simulation.contacts(env)
            fingers = {pair[pair[0] == "scoop"] for pair in contacts if "scoop" in pair and any("gripper/" in name for name in pair)}
            sides = {side for side in ("left", "right") for name in fingers if side in name}
            masses = [float(mass * (inside & active[env]).sum()) for inside in (in_scoop, in_bowl, in_bin)]
            states.append({
                "lift_height_m": float(positions[env, 2] - self.center[2]),
                "bottom_height_m": float((positions[env] + matrices[env] @ self.edge)[2]),
                "front_down_rad": float(np.arctan2(matrices[env, 2, 1], matrices[env, 2, 2])),
                "sand_in_scoop_kg": masses[0], "sand_in_bowl_kg": masses[1], "sand_in_bin_kg": masses[2],
                "sand_elsewhere_kg": float(mass * len(local)) - sum(masses), "fingers_in_contact": len(sides),
                "gripper_touches_tool": bool(fingers), "sand_force_on_scoop_N": [float(value) for value in forces[env]]})
        return states


def evaluate(states):
    """The outcome of an episode from the states at all of its steps"""
    last, clear = states[-1], WALL + BIN_HEIGHT
    lifted = max(state["lift_height_m"] for state in states) >= LIFTED
    held = last["fingers_in_contact"] == 2
    touched = any(state["gripper_touches_tool"] for state in states)
    scooped = max([state["sand_in_scoop_kg"] for state in states if state["bottom_height_m"] > clear], default=0.0)
    enough = SUCCESS_IN_BOWL * CAPACITY
    success = held and last["sand_in_bowl_kg"] >= enough
    failure = None
    if not success:
        failure = ("no_touch" if not touched else "touched_no_lift" if not lifted else "dropped" if not held else
                   "too_little_scooped" if scooped < enough else "spilled")
    return {"success": success, "failure_type": failure,
            "milestones": {"touched": touched, "grasped": any(state["fingers_in_contact"] == 2 for state in states), "lifted": lifted,
                           "scooped": scooped >= enough, "dumped": last["sand_in_bowl_kg"] >= enough},
            "metrics": {"sand_in_bowl_kg": last["sand_in_bowl_kg"], "sand_scooped_kg": scooped, "sand_elsewhere_kg": last["sand_elsewhere_kg"],
                        "largest_force_N": float(max(np.linalg.norm(state["sand_force_on_scoop_N"]) for state in states))}}


def phases(states):
    """The segments of an episode by ``PHASE_RULES``"""
    conditions = {"grasp": lambda state: state["fingers_in_contact"] == 2, "lift": lambda state: state["lift_height_m"] >= LIFTED,
                  "dig": lambda state: np.linalg.norm(state["sand_force_on_scoop_N"]) > 0.1,
                  "transport": lambda state: (state["sand_in_scoop_kg"] >= HELD_SAND * CAPACITY
                                              and state["bottom_height_m"] > WALL + BIN_HEIGHT),
                  "dump": lambda state: state["front_down_rad"] > np.radians(30)}
    return find_phases(states, conditions, "scooping_rules_v1", PHASE_RULES)
