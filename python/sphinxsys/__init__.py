"""Liquids with a free surface and moving containers, simulated in many environments at the same time.

All data stay in the memory of the GPU (or of the host, if SPHinXsys is built without SYCL)
and can be used by PyTorch and other libraries without copying them.
"""
import sys

import numpy as np

from . import _sphinxsys
from ._sphinxsys import Array, DivergenceError, Error, Shape, box, cylinder, mesh, set_log, sphere

__all__ = ["Array", "DivergenceError", "Error", "Scene", "Shape", "Simulation",
           "box", "cylinder", "mesh", "set_log", "sphere", "uses_gpu"]

#: Whether the package is built for the GPU.
uses_gpu = _sphinxsys.uses_gpu


def _wait_for_torch():
    """Changes of the data by PyTorch have to be completed before they are used here."""
    torch = sys.modules.get("torch")
    if uses_gpu and torch is not None and torch.cuda.is_initialized():
        torch.cuda.synchronize()


class Scene:
    """The description of one environment, which is repeated ``num_envs`` times.

    Everything is given in the frame of the environment. ``lower`` and ``upper`` have to enclose all solids,
    also when they are moved, and the liquid, also when it is spilled. Otherwise, neighboring environments
    have an influence on each other. ``spacing`` is the distance of the particles. Walls should be at least
    4 spacings thick, because thinner ones do not hold back the liquid reliably. ``forces`` are those of the liquid on the solids,
    see ``Simulation.forces``, which need additional time.
    """

    def __init__(self, lower, upper, spacing, num_envs=1, gravity=(0.0, 0.0, -9.81), gap=0.0, forces=False):
        self._description = _sphinxsys.SceneDescription()
        self._description.set_bounds(lower, upper)
        self._description.spacing = spacing
        self._description.environments = num_envs
        self._description.gravity = gravity
        self._description.gap = gap
        self._description.has_forces = forces
        self._solids = {}

    def set_fluid(self, shape, density=1000.0, max_speed=1.0, viscosity=0.0):
        """``max_speed`` is the expected one. The artificial speed of sound is 10 times of it,
        so that a larger value reduces the time steps. ``viscosity`` is the dynamic one.
        The parts of the shape which are occupied by solids are not filled."""
        self._description.fluid = shape
        self._description.density = density
        self._description.max_speed = max_speed
        self._description.viscosity = viscosity

    def add_solid(self, name, shape, moving=False, center=None):
        """Moving solids rotate about ``center``, by default the center of the bounds of the shape."""
        if center is None:
            center = 0.5 * np.add(*shape.bounds)
        self._description.add_solid(name, shape, moving, center)
        self._solids[name] = moving

    def build(self):
        return Simulation(self)


class _Body:
    """The particles of the liquid or of all solids."""

    def __init__(self, simulation, name):
        self._simulation = simulation
        self._name = name

    @property
    def names(self):
        """The names of the available data."""
        return self._simulation.particle_data_names(self._name)

    @property
    def particles_per_env(self):
        return self._simulation.particles(self._name)

    def __getitem__(self, name):
        """The data used by the simulation, without copying them. The particles of all environments are mixed and
        sorted again during the simulation, see ``"EnvironmentID"``. The positions are in the frame of the system,
        i.e. that of the environment plus ``Simulation.origins``."""
        _wait_for_torch()
        return self._simulation.particle_data(self._name, name)

    def ordered(self, name):
        """A copy with the shape (environments, particles, ...), always with the same order of the particles.
        The positions are in the frame of the environment. The memory is used again by the next call
        with the same name, so that the values have to be copied if they are needed afterwards."""
        _wait_for_torch()
        return self._simulation.ordered_particle_data(self._name, name)


class Simulation:
    """Created by :meth:`Scene.build`. Only to be used by one thread at a time.

    The arrays can be given to ``torch.from_dlpack()``, which shares the memory, or copied with ``numpy()``.
    The values are changed with ``assign()`` or by changing the tensor.
    """

    def __init__(self, scene):
        self._moving = dict(scene._solids)
        self._solid_index = {name: index for index, name in enumerate(self._moving)}
        self._has_forces = scene._description.has_forces
        self._simulation = _sphinxsys.Simulation(scene._description)
        self.fluid = _Body(self._simulation, "fluid")
        self.solids = _Body(self._simulation, "solids")

    num_envs = property(lambda self: self._simulation.num_envs)
    spacing = property(lambda self: self._simulation.spacing)
    sound_speed = property(lambda self: self._simulation.sound_speed)
    advection_steps = property(lambda self: self._simulation.advection_steps)
    acoustic_steps = property(lambda self: self._simulation.acoustic_steps)

    @property
    def time(self):
        """The time since the simulation was built, shared by all environments."""
        return self._simulation.time

    @property
    def env_times(self):
        """The time of each environment since its start or reset."""
        return np.array(self._simulation.environment_times())

    @property
    def solid_names(self):
        """In the order of the second index of the arrays for the motion."""
        return list(self._solid_index)

    # ------ simulation ------
    def step(self, duration):
        """Advance all environments. The gravity and the velocities of the solids are constant during this time.

        :class:`DivergenceError` is raised if the simulation failed in some environments, which are listed in its
        attribute ``environments``. Reset them to continue. The other ones remain valid, but may not have been
        advanced by the full duration."""
        _wait_for_torch()
        self._simulation.step(duration)

    def reset(self, envs=None, state=0):
        """Restore the state of the given environments, by default of all. The state 0 is the initial one."""
        _wait_for_torch()
        envs = range(self.num_envs) if envs is None else np.atleast_1d(np.asarray(envs)).tolist()
        self._simulation.restore([self._check_index(env) for env in envs], state)

    def save_state(self, state=None):
        """Save the state of all environments in the memory of the GPU and return its number.
        A state saved before can be replaced, but not the initial one."""
        _wait_for_torch()
        if state is None:
            return self._simulation.save_state()
        if state == 0:
            raise Error("the initial state can not be replaced")
        self._simulation.overwrite_state(state)
        return state

    def update(self):
        """Required after changing positions of particles."""
        _wait_for_torch()
        self._simulation.update()

    # ------ control, with the environments as the first index ------
    @property
    def gravity(self):
        """(environments, 3)"""
        return self._environment_data("Gravity")

    @property
    def origins(self):
        """(environments, 3), constant"""
        return self._environment_data("Origin")

    @property
    def velocities(self):
        """(environments, solids, 3), of the centers. Values of solids which do not move are ignored."""
        return self._environment_data("Velocity")

    @property
    def angular_velocities(self):
        """(environments, solids, 3)"""
        return self._environment_data("AngularVelocity")

    @property
    def translations(self):
        """(environments, solids, 3), from the initial position"""
        return self._environment_data("Translation")

    @property
    def rotations(self):
        """(environments, solids, 3, 3), from the initial orientation"""
        return self._environment_data("Rotation")

    @property
    def forces(self):
        """(environments, solids, 3), of the liquid on the solids, averaged over the last :meth:`step`."""
        return self._force_data("AverageForce")

    @property
    def torques(self):
        """(environments, solids, 3), as the forces and about the centers, which move with the solids."""
        return self._force_data("AverageTorque")

    def set_gravity(self, gravity, envs=None):
        """One vector or one for each of the environments, which are all by default."""
        self._set(self.gravity, (), gravity, envs)

    def set_velocity(self, solid, velocity=(0.0, 0.0, 0.0), angular_velocity=(0.0, 0.0, 0.0), envs=None):
        """The velocities are kept until they are set again or the environment is reset."""
        if solid not in self._moving:
            raise Error(f"there is no solid '{solid}'")
        if not self._moving[solid]:
            raise Error(f"solid '{solid}' has been added without moving=True")
        entry = (self._solid_index[solid],)
        self._set(self.velocities, entry, velocity, envs)
        self._set(self.angular_velocities, entry, angular_velocity, envs)

    # ------ observation, one value for each environment ------
    def energies(self):
        """Kinetic energy and potential energy, which is zero at the origin of the environment."""
        _wait_for_torch()
        return np.array(self._simulation.mechanical_energies())

    def maximum_speeds(self):
        _wait_for_torch()
        return np.array(self._simulation.maximum_speeds())

    def average_positions(self):
        """Of the liquid, in the frame of the environment."""
        _wait_for_torch()
        return np.array(self._simulation.average_positions())

    def write_vtp(self, folder):
        """Write the particles of all environments for ParaView, one file for each call and body."""
        _wait_for_torch()
        self._simulation.write_vtp(str(folder))

    def _environment_data(self, name):
        _wait_for_torch()
        return self._simulation.environment_data(name)

    def _force_data(self, name):
        if not self._has_forces:
            raise Error("the forces are only computed for a scene with forces=True")
        return self._environment_data(name)

    def _check_index(self, env):
        if not (isinstance(env, int) and 0 <= env < self.num_envs):
            raise IndexError(f"there is no environment {env}, the number of environments is {self.num_envs}")
        return env

    def _set(self, array, entry, value, envs):
        values = array.numpy()
        envs = slice(None) if envs is None else [self._check_index(env) for env in np.atleast_1d(envs).tolist()]
        values[(envs,) + entry] = value
        array.assign(values)
