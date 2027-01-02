# The Python package `hyle`

Simulates a liquid with a free surface, or a granular material, and solids (containers, tools, floating objects) in many environments
at the same time. The data stay in the memory of the GPU and are shared with PyTorch without copying them.

## Build

Required are pybind11 and NumPy. PyTorch is optional.

```bash
cmake -B build -DSPHINXSYS_BUILD_PYTHON_MODULE=ON ...   # other options as usual, e.g. SPHINXSYS_USE_SYCL for the GPU
cmake --build build --target hyle_python
PYTHONPATH=build/python python -m unittest discover -s python/tests
```

Use the Python of the build (`Python_EXECUTABLE`). The libraries of the SYCL compiler have to be found at run time
(`LD_LIBRARY_PATH`). Without SYCL, the module computes on the CPU in double precision.

## Use

```python
import numpy as np
import hyle
import torch

dp, wall = 0.01, 0.04  # m, distance of the particles and thickness of the walls
cup = hyle.box((-wall, -wall, -wall), (0.2 + wall, 0.2 + wall, 0.2)) - hyle.box((0, 0, 0), (0.2, 0.2, 0.3))

# one environment, which is repeated 16 times
scene = hyle.Scene(lower=(-0.2, -0.2, -0.2), upper=(0.4, 0.4, 0.4), spacing=dp, num_envs=16)
scene.set_fluid(hyle.box((0, 0, 0), (0.2, 0.2, 0.1)), density=1000.0, max_speed=1.5, viscosity=1.0e-3)
scene.add_solid("cup", cup, moving=True, center=(0.1, 0.1, 0.0))
simulation = scene.build()

velocity = np.zeros((16, 3))
velocity[:, 0] = np.linspace(-0.2, 0.2, 16)
simulation.set_velocity("cup", velocity)
for _ in range(10):
    simulation.step(0.02)  # s
    position = torch.from_dlpack(simulation.fluid.ordered("Position"))  # (16, particles, 3), on the GPU
    print(position.mean(dim=1)[:, 0])
simulation.reset([0, 3])  # the other environments continue
```

The velocities can also be written from PyTorch:

```python
velocities = torch.from_dlpack(simulation.velocities)  # (environments, solids, 3)
velocities[:, 0, 0] = 0.1
```

- Shapes are `box`, `sphere`, `cylinder` and `mesh` (STL file), combined with `+` and `-`.
- `simulation.fluid["Velocity"]` is the memory used by the solver, in which the particles of all environments are mixed.
  `simulation.fluid.ordered("Velocity")` is sorted by environment, always with the same order of the particles.
  Its memory is used again by the next call with the same name: use `clone()` to keep the values.
- `simulation.fluid.names` lists the available data.
- `scene.set_granular(shape, density, friction_angle)` is a dry granular material such as sand instead of the liquid.
  Its particles are `simulation.granular`, those of a liquid `simulation.fluid`, and `simulation.medium` is either of them.
- `scene.set_soft(shape, youngs_modulus, density, poisson_ratio, friction, fixed, damping)` is an elastic body with large deformation,
  which solids can press, grip and lift. Its particles are `simulation.soft`, and `simulation.soft_forces` are its forces on
  the solids. It can be used together with a liquid, which then also acts on the soft body, but not with a granular material. `damping` (0 to 1, normally 1) removes
  vibrations with the wavelength of the particles. With small values, they let the body slide on a slope or from a grip.
- Solids are fixed, move with given velocities (`moving=True`) or are free (`density=...`), i.e. moved by the liquid,
  the gravity and the contact with other solids. `set_mass()` gives free solids another mass in each environment.
- `add_solid(..., moving=True, density=..., max_force=..., max_torque=...)` is a driven solid, e.g. a tool held by a robot:
  it is accelerated to the velocities given by `set_velocity()`, but stopped by obstacles. `drive_forces` are those of the drive.
  `set_drive_limits(name, 0, 0)` releases it.
- `add_joint("hinge", "lid", "box", position, axis)` connects two solids, or a solid with the frame of the environment.
  Other types are "fixed", "slider" and "ball". `joint_forces` and `joint_torques` are available.
- `add_inlet()` is a nozzle, whose speed is changed for each environment with `set_inlet()`, and `add_outlet()` a box
  in which liquid is removed. The arrays keep their shape: `fluid.ordered("Active")` is 1 for the particles
  taking part in the simulation, and the values of the other ones are zero, except for their positions.
- With `Scene(..., forces=True)` or a free solid, `forces` and `torques` are those of the liquid on the solids,
  averaged over the last `step()`. `contact_forces` are those between solids, if one of them is free.
- `save_state()` and `reset(envs, state)` keep and restore states in the memory of the GPU.
- `DivergenceError.environments` lists the environments in which the simulation failed. Reset them to continue.

## Robots

`hyle.robot` needs the package `mujoco` and the models of [MuJoCo Menagerie](https://github.com/google-deepmind/mujoco_menagerie),
whose folder is given by the environment variable `HYLE_ROBOT_MODELS`. Each model there has its own license.

```python
from hyle import robot

cell = robot.Cell(scene, arm="ur5e", gripper="robotiq_2f85", base=(-0.6, 0, 0))  # scene is a hyle.Scene
cell.add_object("table", [robot.Box((-0.2, -0.2, -0.04), (0.2, 0.2, 0.0))])
cell.add_object("cup", robot.open_box((-0.03, -0.03, 0.04), (0.03, 0.03, 0.12), wall=0.04), mass=0.2)
simulation = cell.build()

joints = simulation.inverse_kinematics_path(positions, rotations)  # of the point between the fingers
simulation.set_joint_positions(joints[0])
for target in joints:
    simulation.set_joint_targets(target)
    simulation.set_gripper(0.0)  # 0 is open and 1 closed
    simulation.step(0.02)
```

- Arms are "panda", "fr3" and "ur5e", grippers "panda_hand" and "robotiq_2f85", in any combination. Another one is described by
  `robot.Arm` or `robot.Gripper`: its file, the initial joint positions, and the point between the fingers. An arm needs one
  position actuator for each joint, and a gripper a single actuator.
- Objects are made of boxes, cylinders and spheres, which are used for the liquid and for the contact in MuJoCo.
- The motion and the forces are exchanged every 10 ms, every 4 ms with a granular material and every 2 ms with a soft body. If an object is much
  lighter than the sand in or around it and not held firmly, the simulation can still fail. Then use `cell.build(interval=0.002)`. `simulation.liquid` is the `hyle.Simulation`, and `simulation.data` is a
  list with the `mujoco.MjData` of each environment.
- `simulation.render(env, camera)` draws the robot and the particles of the liquid.
- `cell.add_fingers()` lets the fingers touch a soft body. Otherwise, the robot itself is not in contact with the particles.
- `inverse_kinematics_path()` refuses paths on which the arm touches something. It does not find a way around it, and
  the gripper and the objects in it are not checked.
- The fingers of the Robotiq gripper move a few millimeters forward when they close, and so does an object between them.
- Liquid which falls out of the scene gets faster and faster until the simulation fails. Remove it with `scene.add_outlet()`.
- `cell.add_camera(name, position, target)` adds a camera to the scene, or with `on_gripper=True` to the gripper.

## Recording

`hyle.recording.Recorder` writes episodes in the format IRE-v1. It needs `pyarrow` and `imageio-ffmpeg`.
[examples/record_episodes.py](examples/record_episodes.py) is a complete example:

```
python examples/record_episodes.py pouring <folder> <session id> 8              # 8 episodes, or scooping, gripping, pressing
python tools/validate_ire.py <folder>/ire_v1/<session id>                       # checks the files, writes VALIDATION.md
python tools/ire_views.py sft <folder>/ire_v1/<session id> <new folder>         # for imitation learning
python tools/ire_views.py icl <folder>/ire_v1/<session id> <new folder>         # as context for a policy
```

- Call `log_step` before each action and `end_episode` at the end, and `log_inference` when a model computes actions.
- Each row has the observation, the action and what was reached by it. The last row has only an observation.
- Values which a real robot can not measure, such as the poses of objects, are in columns beginning with `privileged.`.
  The converted data do not contain them.
- The images are drawn by other processes after each episode, so that the simulation does not wait for them.
- The view `sft` has the layout of a LeRobot dataset v2.1. It was not tested with the LeRobot package.
- Water, sand and soft bodies are drawn as small balls, so the images are not realistic.

## Examples

[examples/robot_pouring.py](examples/robot_pouring.py) lets a robot grasp a cup and pour the water into a bowl.
[examples/robot_scooping.py](examples/robot_scooping.py) lets a robot take sand from a bin with a scoop and put it into a bowl.
[examples/robot_soft.py](examples/robot_soft.py) lets a robot put a soft cube on a plate, or press a probe into a soft pad.
[examples/pouring.py](examples/pouring.py) pours water from a cup into a bowl.
[examples/stirring.py](examples/stirring.py) stirs water with floating and sunken balls and reads the torque on the rod.
[examples/filling.py](examples/filling.py) fills cups from a faucet, which is closed when the target is reached.

## Validation

[validation/dambreak_obstacle.py](validation/dambreak_obstacle.py) computes a dam break with an obstacle and
[validation/compare_dambreak.py](validation/compare_dambreak.py) compares it with an experiment. With a spacing of 5 mm, the water
heights differ by 2 to 4 cm (root mean square, initial height 55 cm), and the pressures on the front of the obstacle after
the impact phase (2 to 4 s) by less than 10 %. The peaks of impact pressures are not reliable, because they depend on
the artificial speed of sound (`max_speed`), and the pressure is too high near the ground shortly after the impact.

[validation/heave_decay.py](validation/heave_decay.py) releases a sphere above its floating position and
[validation/compare_heave_decay.py](validation/compare_heave_decay.py) compares the motion with an experiment. The period is
right within 5 %, and the ratio of successive swings is 0.74 to 0.79 (experiment 0.73 to 0.74). For a drop height of 0.09 m, the
curves nearly agree. For 0.15 m, where the sphere starts outside of the water, the first trough is 28 to 31 % too small, and
for 0.03 m, which is only a few spacings, it is between 21 % too small and 31 % too large. With a spacing of 0.01 m, the sphere vibrates after
about 1.5 s. Water at rest also keeps a velocity of some cm/s.

[validation/granular_collapse.py](validation/granular_collapse.py) computes the collapse of a column of sand and compares the
deposit with laws found in experiments. For a friction angle of 30 degrees and equal height and radius, the radius increases by 1.30
(experiments 1.24) and the final height is 0.61 (0.58) with 40 spacings in the radius. With only 10 spacings, the radius increases
by 0.90. For 40 degrees, the height is 21 % too small, and the spreading depends more on the friction angle than in experiments.

## Limits

- One liquid or one granular material in a scene, which are weakly compressible. There is no surface tension and no air.
- There is one soft body in each environment, without contact with itself. In [validation/soft_body.py](validation/soft_body.py),
  the force for compressing a cube is 4, 2 and 2% too small with 10, 20 and 32 particles for its height. The force on a sphere pressed
  into a layer by 7 to 13% of its thickness is 6 to 7, 5 to 6 and 5% smaller than that of an equation for thin layers. If the sphere
  is pressed in by less than one particle distance, the error is larger. On a slope the cube sticks without creep below the friction angle,
  and slides with the right acceleration above it, except for an error of 5% just above this angle.
- In [validation/soft_in_liquid.py](validation/soft_in_liquid.py), soft cubes with 0.3, 0.5 and 0.8 times the density of water float with
  0.26, 0.48 and 0.81 of their volume in the water with 10 particles for the height, and 0.29, 0.49 and 0.80 with 20. A soft layer
  on the ground is compressed by the water above it 28, 17 and 14% too much with 10, 16 and 20 particles.
- If a gripper closes on a soft body under water, a film of water one or two particles thick can be trapped between them. Its
  particles vibrate, and the forces are then unreliable. Without trapped water, gripping under water works.
- The simulation of a soft body fails if it is locally compressed by more than about 60%, e.g. by a tool with sharp edges.
  Tools and fingers must be at least 3 spacings thick.
- The granular material is a continuum: single grains, lumps and segregation are not computed.
  It sticks to all solids as if they were rough. Do not press it against a wall with a tool driven by given velocities:
  if it can not get out of the way, the simulation fails. Inlets are only for liquids.
- Solids which move slowly in a liquid still feel a small false resistance, which decreases with the spacing, see
  [validation/forced_heave.py](validation/forced_heave.py). Several meters below the surface it is larger, and the added mass too small.
- The pressure on solids is computed on the faces of their cubic cells. In each environment, the sum of the forces of the liquid on all solids and the soft body is
  exactly the opposite of that on the liquid, e.g. the weight of water in a cup. For this, a small difference is distributed over the wet surfaces.
  If there are several containers, a small part of an error in one of them acts on the others.
  The forces on all solids are therefore also computed for a soft body in a liquid if `forces=False`.
- Free solids with less than about 5 % of the density of the liquid are unstable.
- Forces on solids have errors of some percent if these are about 8 spacings wide, and larger ones if they are smaller.
  Floating solids are up to half a spacing too high. Both errors decrease with the spacing.
- The contact of solids is soft, and friction allows a slow creep. Solids moving with given velocities do not stop
  at other ones, but driven ones do. A solid or soft body lying on the ground is not lifted by the buoyancy until the liquid gets below it.
- Joints have no limits and no motors, other than that a driven solid can be connected. Free solids start at rest and are homogeneous, other values can be assigned to
  `velocities`, `masses` and `inertias`.
- The liquid in a nozzle moves with the given speed against any pressure. Its volume is finite, and removed liquid
  is only available again after a reset.
- All environments have the same geometry and time step. A violent flow in one of them
  reduces the time step of all.
- The time step is proportional to the spacing and inversely proportional to `max_speed`.
- `lower` and `upper` have to enclose everything that moves, otherwise neighboring environments influence each other.
- One thread at a time for each simulation.
