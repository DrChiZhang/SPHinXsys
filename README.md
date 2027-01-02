# Hyle – a multi-physics engine for embodied AI

Hyle generates training data for robots that handle liquids, soft and granular materials.
It is based on smoothed particle hydrodynamics (SPH). The name (/ˈhaɪli/, Greek ὕλη) is Aristotle's word for matter,
which can take any form.

[![License](https://img.shields.io/badge/License-Apache_2.0-blue.svg)](LICENSE)

Hyle is an independent fork of [SPHinXsys](https://github.com/Xiangyu-Hu/SPHinXsys) and not affiliated with it.
The numerical methods and most of the code come from that project, and the C++ library keeps its name.
See [Origin and citation](#origin-and-citation).

![Water poured from a cup into a bowl in four environments](assets/pouring.png)

*One scene in four environments computed at the same time, each with its own rotation speed of the cup.
More than 99 % of the water ends in the bowl up to 2.3 rad/s, and 94 % at 3 rad/s. Side view of all particles, from
[python/examples/pouring.py](python/examples/pouring.py).*

## Why

Pouring, stirring, scooping and handling tissue depend on physics that simulators of rigid bodies leave out.
SPH describes liquids, elastic solids and granular materials with the same kind of particles, so splashing, large deformation
and contact do not need remeshing. The aims of Hyle are:

- **Physics that can be checked.** Results are compared with experiments and analytical solutions, and deviations are published.
- **Many environments on one GPU.** They run as one batch, and each one is controlled, observed and reset on its own.
- **Data that stay on the GPU.** Positions, velocities and forces are shared with PyTorch without copying.

## What works today

The project is under development. The Python interface covers liquids, granular materials, rigid bodies and elastic soft bodies. Soft bodies can be used together with a liquid, granular materials only with rigid bodies. Other materials are available in C++ only.

| | Python, many environments | C++ |
|---|:---:|:---:|
| Liquid with a free surface | yes | yes |
| Rigid bodies: fixed, moving, free, or driven with limited force | yes | yes |
| Contact and joints (fixed, hinge, slider, ball) | yes | yes |
| Inlets and outlets | yes | yes |
| Forces and torques of the material on solids | yes | yes |
| Elastic soft bodies, pressed and gripped by rigid ones, also in a liquid | yes | yes |
| Plastic solids | – | yes |
| Dry granular materials such as sand, as a continuum | yes | yes |
| Shells, muscles, heat and mass transfer | – | yes, partly on the CPU only |
| Robot arms and grippers, simple images, computed by MuJoCo | yes | – |
| Recorded episodes of robots for training | yes | – |

What this means for the tasks we aim at:

| Task | State |
|---|---|
| Pouring and filling | examples in Python, also with a robot |
| Stirring | example in Python, forces not compared with experiments |
| Underwater and floating objects | possible in Python, but floating objects are damped too much |
| Scooping granular materials | example with a robot, the force on the tool is not compared with experiments |
| Handling soft tissue | pressing and gripping with a robot, elastic material only, no cutting. Possible under water, but forces are unreliable if a thin film of water is trapped in the grip |

## Robots

![Three robots pour water into a bowl](assets/robot_pouring.png)

*Franka Panda, Franka FR3 and UR5e with the Franka hand or the Robotiq 2F-85. The cup is held by friction, and the arm feels the
weight of the water. From [python/examples/robot_pouring.py](python/examples/robot_pouring.py).*

![Robots grip a soft cube and press a probe into a soft pad](assets/robot_soft.png)

*A soft cube is held by friction, and a probe is pressed into a pad as soft as tissue. From
[python/examples/robot_soft.py](python/examples/robot_soft.py).*

`hyle.robot` connects the liquid, the sand or the soft body with [MuJoCo](https://github.com/google-deepmind/mujoco), which computes the robot and the
contact with the objects. Arms and grippers are chosen by name, and other ones are added with a few lines. MuJoCo is optional.

`hyle.recording` records episodes with the states and the images of several cameras, the actions, what was reached, and the result,
successful or not. They can be converted to a dataset for imitation learning. See [python/README.md](python/README.md).

## Quick start

Needed are a C++ compiler, CMake, Eigen, TBB, Boost and spdlog, and for the Python module pybind11 and NumPy.
PyTorch is optional. There is no pip package yet.

```bash
cmake -B build -DCMAKE_BUILD_TYPE=Release -DSPHINXSYS_2D=OFF -DSPHINXSYS_BUILD_TESTS=OFF -DSPHINXSYS_BUILD_PYTHON_MODULE=ON
cmake --build build --target hyle_python -j
PYTHONPATH=build/python python python/examples/pouring.py 4
```

This version computes on the CPU. For an NVIDIA GPU, use the open-source
[DPC++ compiler](https://github.com/intel/llvm) with its CUDA backend and oneDPL, and add

```bash
-DCMAKE_CXX_COMPILER=<DPC++>/bin/clang++ -DSPHINXSYS_USE_SYCL=ON -DSPHINXSYS_SYCL_TARGETS=nvidia_gpu_sm_90
```

where `sm_90` stands for an H100. Only this combination has been tested.

```python
import numpy as np
import hyle
import torch

dp, wall = 0.01, 0.04  # m, distance of the particles and thickness of the walls
cup = hyle.box((-wall, -wall, -wall), (0.2 + wall, 0.2 + wall, 0.2)) - hyle.box((0, 0, 0), (0.2, 0.2, 0.3))

scene = hyle.Scene(lower=(-0.2, -0.2, -0.2), upper=(0.4, 0.4, 0.4), spacing=dp, num_envs=16)
scene.set_fluid(hyle.box((0, 0, 0), (0.2, 0.2, 0.1)), density=1000.0, max_speed=1.5, viscosity=1.0e-3)
scene.add_solid("cup", cup, moving=True, center=(0.1, 0.1, 0.0))
simulation = scene.build()

velocity = np.zeros((16, 3))
velocity[:, 0] = np.linspace(-0.2, 0.2, 16)  # m/s, a different one in each environment
simulation.set_velocity("cup", velocity)
for _ in range(10):
    simulation.step(0.02)  # s
    position = torch.from_dlpack(simulation.fluid.ordered("Position"))  # (16, particles, 3)
simulation.reset([0, 3])  # the other environments continue
```

[python/README.md](python/README.md) describes the whole interface and its limits.

## Speed

Dam break on one H100, particles of the liquid only, without control and observation:

| Particles per environment | Environments | Time steps per second, sum of all environments |
|---:|---:|---:|
| 8 000 | 1 | 3 730 |
| 8 000 | 16 | 32 400 |
| 8 000 | 64 | 44 800 |
| 1 000 | 64 | 159 000 |
| 1 000 | 256 | 283 000 |

These are acoustic time steps, of which one second of simulated time needs thousands. As an example, 2.5 s of pouring with
four environments (1872 particles of water in each) took 15 892 steps and 5.7 s on a shared GPU.

## How far the results can be trusted

| Comparison | Agrees | Does not agree |
|---|---|---|
| Dam break with an obstacle, [SPHERIC test 2](https://www.spheric-sph.org/tests/test-02) | water heights within 2 to 4 cm (initially 55 cm), pressures 2 to 4 s after the start within 4 to 9 % | peaks of impact pressures; pressure near the ground shortly after the impact, 33 to 39 % too high |
| Heave decay of a floating sphere, [Kramer et al. 2021](https://www.mdpi.com/1996-1073/14/2/269) | period within 5 % | amplitude: between -31 and +31 % for the first trough, although the damping afterwards is right within 9 %; with the finest spacing the sphere vibrates after 1.5 s |
| Forced heave of a sphere, potential flow | added mass within 20 %, 0.45 m below the surface within 5 %; damping of a floating sphere 0.24 to 0.29 instead of 0.24 | damping of a submerged sphere 0.06 to 0.18 instead of 0, and 0.33 at a depth of 3 m, where the added mass is also far too small |
| Compression and indentation of a soft body, analytical | force for compression within 2 %, on a sphere pressed into a layer about 5 %, with 32 particles across the height | with 10 particles, indentation forces are 6 to 7 % too small, and 17 % for the smallest depth |
| Soft cubes floating in water and a soft layer below water, analytical | submerged part of the volume within 0.02 with 16 particles across the height | with 10 particles, the error of the submerged part is up to 0.04; the layer is compressed 28 % too much, and still 14 % with 20 |
| Buoyancy of a submerged box, analytical | 3 % too high with 16 particles across its thickness | 8 % too high with 8 particles and 23 % with 4 |

Water at rest also keeps a velocity of some cm/s. We recommend solving these problems before training on
quantities that depend on them, such as the motion of floating objects or impact forces.
The scripts are in [python/validation](python/validation). All open problems are listed in
[DEVELOPMENT_PLAN.md](DEVELOPMENT_PLAN.md) and the measurements in [DEVELOPMENT_LOG.md](DEVELOPMENT_LOG.md) (both in Chinese).

## Next steps

1. Keep water at rest without motion, which is also the largest remaining error for floating objects.
2. Compare forces on tools with experiments.
3. Gripping soft bodies under water, where a thin film of water between the surfaces is not resolved.

## Differences from SPHinXsys

- Batched environments, states which are saved and restored in memory, and the Python module in `python/`.
- The dam break runs 2.4 to 2.9 times faster on the GPU than in the version from which the fork started.
- Simbody is optional (`-DSPHINXSYS_USE_SIMBODY=ON`) and only needed by some older cases.
- Errors are reported with exceptions instead of ending the process.
- Corrections of the density summation, rigid bodies and random numbers change some results.
- Only 3D is developed further. The 2D code is kept but frozen.

The C++ library is used as before: see the [tutorials and documentation](https://www.sphinxsys.org/html/sphinx_index.html)
of SPHinXsys and the cases in [tests](tests).

## Origin and citation

Hyle is built on [SPHinXsys](https://github.com/Xiangyu-Hu/SPHinXsys), an open-source library.
Please cite the following paper if you use this software:

> C. Zhang, M. Rezavand, Y. Zhu, Y. Yu, D. Wu, W. Zhang, J. Wang, X. Hu,
> "SPHinXsys: an open-source multi-physics and multi-resolution library based on smoothed particle hydrodynamics",
> Computer Physics Communications, 267, 108066, 2021. [doi:10.1016/j.cpc.2021.108066](https://doi.org/10.1016/j.cpc.2021.108066)

The numerical methods are described in these [publications](assets/publication.md).

Problems with the parts that were added here belong to the issues of this repository, not to those of the original project.
The license is [Apache 2.0](LICENSE).
