"""Liquids or granular materials and moving solids, simulated in many environments at the same time.

All data stay in the memory of the GPU (or of the host, if SPHinXsys is built without SYCL)
and can be used by PyTorch and other libraries without copying them.
"""
import sys

import numpy as np

from . import _hyle
from ._hyle import Array, DivergenceError, Error, Shape, box, cylinder, mesh, set_log, sphere

__all__ = ["Array", "DivergenceError", "Error", "Scene", "Shape", "Simulation",
           "box", "cylinder", "mesh", "set_log", "sphere", "uses_gpu"]

#: Whether the package is built for the GPU.
uses_gpu = _hyle.uses_gpu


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
    see ``Simulation.forces``, which need additional time. ``friction`` is the coefficient for the contact of
    free solids with each other and with the other ones.
    """

    def __init__(self, lower, upper, spacing, num_envs=1, gravity=(0.0, 0.0, -9.81), gap=0.0, forces=False, friction=0.3):
        self._description = _hyle.SceneDescription()
        self._description.set_bounds(lower, upper)
        self._description.spacing = spacing
        self._description.environments = num_envs
        self._description.gravity = gravity
        self._description.gap = gap
        self._description.has_forces = forces
        self._description.friction = friction
        self._has_free_solids = False
        self._with_density = set()
        self._solids = {}
        self._driven = set()
        self._joints = []
        self._inlets = []

    def set_fluid(self, shape=None, density=1000.0, max_speed=1.0, viscosity=0.0):
        """``max_speed`` is the expected one. The artificial speed of sound is 10 times of it,
        so that a larger value reduces the time steps. ``viscosity`` is the dynamic one.
        The parts of the shape which are occupied by solids are not filled. Without a shape, there is only liquid from inlets."""
        self._description.fluid = shape
        self._description.density = density
        self._description.max_speed = max_speed
        self._description.viscosity = viscosity
        self._description.is_granular = False

    def set_granular(self, shape, density=1600.0, friction_angle=30.0, cohesion=0.0, max_speed=1.0, poisson_ratio=0.3):
        """A dry granular material such as sand, instead of a liquid. It is computed as a continuum, without single grains.

        ``density`` is that of the bulk including the pores, ``friction_angle`` is in degrees and ``cohesion`` in Pa.
        The stiffness is reduced, so that the speed of sound is 10 times of ``max_speed``, the expected one.
        The material sticks to solids, i.e. the friction at their surface is that in the material.
        It is at rest at the beginning, if the shape is supported by solids."""
        self.set_fluid(shape, density, max_speed)
        self._description.is_granular = True
        self._description.friction_angle = np.radians(friction_angle)
        self._description.cohesion = cohesion
        self._description.poisson_ratio = poisson_ratio

    def set_soft(self, shape, youngs_modulus, density=1000.0, poisson_ratio=0.45, friction=0.5, fixed=None, max_speed=None,
                 damping=1.0):
        """An elastic body with large deformation (Neo-Hookean), e.g. tissue or rubber, one in each environment.

        It has contact with the solids, with static and sliding friction given by the coefficient ``friction``, but not with
        itself. It must not overlap with them at the beginning. The particles in the shape ``fixed`` do not move.
        The time steps are given by the speed of sound in the body, which increases with the stiffness (Pa) and
        when the Poisson ratio approaches 0.5. ``max_speed`` is the largest expected speed of the solids, by default 1.
        ``damping`` from 0 to 1 is that of the deformation. It is like a viscosity which is proportional to the spacing and to the
        speed of sound, and has no influence on the forces at rest. With a small one, surfaces vibrate when they slide slowly.
        Local compressions of more than about 60%, which also sharp edges of tools cause, can make the simulation diverge.
        A soft body together with a liquid or a granular material is not possible yet."""
        self._description.set_soft_body(shape, fixed, density, youngs_modulus, poisson_ratio, friction, damping)
        if max_speed is not None:
            self._description.max_speed = max_speed

    def add_solid(self, name, shape, moving=False, center=None, density=None,
                  max_force=None, max_torque=None):
        """A solid is fixed, moves with given velocities (``moving=True``) or is free (with a ``density``),
        so that it is moved by the liquid and the gravity. Moving solids rotate about ``center``, by default
        the center of the bounds of the shape, free ones about their mass center. Free solids need ``forces``,
        which are computed also if this is not requested.

        A solid with both, ``moving=True`` and a ``density``, is driven: it is accelerated to the given velocities,
        but not with more than ``max_force`` and ``max_torque``, so that it is stopped by obstacles. Both are required."""
        driven = moving and density is not None
        if driven != (max_force is not None) or driven != (max_torque is not None):
            raise Error(f"solid '{name}' needs max_force and max_torque if it is moving and has a density, and only then")
        if driven and not (max_force > 0.0 and max_torque > 0.0):
            raise Error(f"the maximum force and torque of solid '{name}' have to be positive")
        if density is not None:
            if not density > 0.0:
                raise Error(f"the density of solid '{name}' has to be positive, but is {density}")
            if not moving and center is not None:
                raise Error(f"solid '{name}' is free and rotates about its mass center, so that no center can be given")
        if center is None:
            center = 0.5 * np.add(*shape.bounds)
        self._description.add_solid(name, shape, moving, center, density or 0.0, max_force or 0.0, max_torque or 0.0)
        if driven:
            self._driven.add(name)
        self._solids[name] = moving or density is not None
        if density is not None:
            self._description.has_forces = True
            self._has_free_solids = True
            self._with_density.add(name)

    def add_joint(self, type, child, parent=None, position=(0, 0, 0), axis=(0, 0, 1), damping=0.0):
        """Connect two solids, or a solid with the frame of the environment, and return the index of the joint.

        ``type`` is "fixed", "hinge" (rotation about ``axis``), "slider" (translation along ``axis``) or "ball".
        The child needs a density. ``position`` is the connected point and ``axis`` moves with the parent.
        ``damping`` is the torque, or force of a slider, for a unit of the velocity of the joint.
        Connected solids have no contact with each other and may overlap."""
        if child in self._solids and child not in self._with_density:
            raise Error(f"the child '{child}' of a joint needs a density")
        self._description.add_joint(type, child, parent or "", position, axis, damping)
        self._joints.append(type)
        return len(self._joints) - 1

    def add_inlet(self, name, position, direction, radius, volume, speed=0.0):
        """A nozzle from which the liquid flows into the environment. ``position`` is the center of the round opening.

        ``volume`` is available in each environment, including the liquid in the nozzle, which is the part of
        4 spacings before the opening, filled from the beginning. The liquid in it always moves with ``speed`` in
        ``direction``, also against solids, so that none should be there. The speed can be changed for
        each environment with :meth:`Simulation.set_inlet`. The flow rate is the speed times :meth:`Simulation.inlet_area`.
        With an inlet, other liquid (:meth:`set_fluid`) is optional, but its parameters are also used for the inlets."""
        self._description.add_inlet(name, position, direction, radius, volume, speed)
        self._inlets.append(name)

    def add_outlet(self, lower, upper):
        """Liquid in the box is removed. With an inlet or an outlet, this is also done outside of the environment."""
        self._description.add_outlet(lower, upper)

    def build(self):
        return Simulation(self)


class _Body:
    """The particles of the liquid, the granular material, the soft body or of all solids."""

    def __init__(self, simulation, name):
        self._simulation = simulation
        self._name = name

    @property
    def names(self):
        """The names of the available data."""
        return self._simulation.particle_data_names(self._name)

    @property
    def particles_per_env(self):
        """Constant, including the particles which are not active, see :meth:`active_per_env`."""
        return self._simulation.particles(self._name)

    def active_per_env(self):
        """The number of particles which take part in the simulation. It only changes with inlets and outlets."""
        if "Active" not in self.names:
            return np.full(self._simulation.num_envs, self.particles_per_env)
        return self.ordered("Active").numpy().sum(axis=1)

    def __getitem__(self, name):
        """The data used by the simulation, without copying them. The particles of all environments are mixed and
        sorted again during the simulation, see ``"EnvironmentID"``. The positions are in the frame of the system,
        i.e. that of the environment plus ``Simulation.origins``. With inlets or outlets, the number of particles changes
        with each step or reset, so that the data has to be requested again."""
        _wait_for_torch()
        return self._simulation.particle_data(self._name, name)

    def ordered(self, name):
        """A copy with the shape (environments, particles, ...), always with the same order of the particles.
        With inlets or outlets, it includes those which are not active, i.e. have not yet entered or have been removed.
        Their values are zero, other than the positions, and ``ordered("Active")`` is 1 for the other ones.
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
        self._driven = set(scene._driven)
        self._number_of_joints = len(scene._joints)
        self._has_free_solids = scene._has_free_solids
        self._inlet_index = {name: index for index, name in enumerate(scene._inlets)}
        self._simulation = _hyle.Simulation(scene._description)
        self.is_granular = scene._description.is_granular
        #: The particles of the liquid or of the granular material
        self.medium = _Body(self._simulation, "fluid")
        #: The particles of the soft body. Its deformation is given by "DeformationGradient".
        self.soft = _Body(self._simulation, "soft")
        self._main_body = "fluid" if "fluid" in self._simulation.body_names else "soft"
        self.solids = _Body(self._simulation, "solids")

    @property
    def fluid(self):
        """The particles of the liquid"""
        if self.is_granular:
            raise Error("there is no liquid, but a granular material")
        return self.medium

    @property
    def granular(self):
        """The particles of the granular material"""
        if not self.is_granular:
            raise Error("there is no granular material, but a liquid")
        return self.medium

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
        """(environments, solids, 3), of the centers, which are the mass centers for solids with a density.
        Values of solids which do not move are ignored."""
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

    @property
    def soft_forces(self):
        """(environments, solids, 3), of the soft body on the solids, averaged over the last step"""
        return self._soft_data("SoftAverageForce")

    @property
    def soft_torques(self):
        """(environments, solids, 3), about the moved centers"""
        return self._soft_data("SoftAverageTorque")

    @property
    def contact_forces(self):
        """(environments, solids, 3), between solids, if one of them is free, averaged over the last :meth:`step`.
        They are not included in :attr:`forces`."""
        return self._contact_data("ContactAverageForce")

    @property
    def contact_torques(self):
        """(environments, solids, 3), about the centers, which move with the solids."""
        return self._contact_data("ContactAverageTorque")

    @property
    def target_velocities(self):
        """(environments, solids, 3), of the ``center`` of driven solids"""
        return self._environment_data("TargetVelocity")

    @property
    def target_angular_velocities(self):
        """(environments, solids, 3), of driven solids"""
        return self._environment_data("TargetAngularVelocity")

    @property
    def max_forces(self):
        """(environments, solids), limits of the drives"""
        return self._environment_data("MaximumForce")

    @property
    def max_torques(self):
        """(environments, solids), limits of the drives"""
        return self._environment_data("MaximumTorque")

    @property
    def drive_forces(self):
        """(environments, solids, 3), of the drives on driven solids, averaged over the last :meth:`step`."""
        return self._environment_data("DriveAverageForce")

    @property
    def drive_torques(self):
        """(environments, solids, 3), about the mass centers"""
        return self._environment_data("DriveAverageTorque")

    @property
    def joint_forces(self):
        """(environments, joints, 3), on the child at the connected point, averaged over the last :meth:`step`."""
        return self._joint_data("JointAverageForce")

    @property
    def joint_torques(self):
        """(environments, joints, 3), on the child in addition to the forces"""
        return self._joint_data("JointAverageTorque")

    @property
    def inlet_speeds(self):
        """(environments, inlets), negative values are the same as zero"""
        if not self._inlet_index:
            raise Error("there is no inlet")
        return self._environment_data("InletSpeed")

    @property
    def masses(self):
        """(environments, solids), zero for solids which are not free."""
        return self._environment_data("Mass")

    @property
    def inertias(self):
        """(environments, solids, 3, 3), about the mass center with the initial orientation"""
        return self._environment_data("Inertia")

    def set_mass(self, solid, mass, envs=None):
        """Change the mass of a free solid and its inertia by the same factor."""
        index = self._index_of_solid(solid)
        masses = self.masses.numpy()
        if not masses[0, index] > 0.0:
            raise Error(f"solid '{solid}' is not free")
        before = masses[:, index].copy()
        envs = slice(None) if envs is None else [self._check_index(env) for env in np.atleast_1d(envs).tolist()]
        masses[envs, index] = mass
        if not (masses[:, index] > 0.0).all():
            raise Error("masses have to be positive")
        inertias = self.inertias.numpy()
        inertias[:, index] *= (masses[:, index] / before)[:, None, None]
        self.masses.assign(masses)
        self.inertias.assign(inertias)

    def set_gravity(self, gravity, envs=None):
        """One vector or one for each of the environments, which are all by default."""
        self._set(self.gravity, (), gravity, envs)

    def set_velocity(self, solid, velocity=(0.0, 0.0, 0.0), angular_velocity=(0.0, 0.0, 0.0), envs=None):
        """The velocities are kept until they are set again or the environment is reset.
        For a free solid, they are only the initial ones, and for a driven one those to be reached."""
        index = self._index_of_solid(solid)
        if not self._moving[solid]:
            raise Error(f"solid '{solid}' has been added without moving=True")
        entry = (index,)
        if solid in self._driven:
            self._set(self.target_velocities, entry, velocity, envs)
            self._set(self.target_angular_velocities, entry, angular_velocity, envs)
        else:
            self._set(self.velocities, entry, velocity, envs)
            self._set(self.angular_velocities, entry, angular_velocity, envs)

    def set_inlet(self, name, speed, envs=None):
        """The speed of the liquid in the nozzle, one value or one for each of the environments.
        It should not be larger than ``max_speed`` of the liquid."""
        self._set(self.inlet_speeds, (self._index_of_inlet(name),), speed, envs)

    def inlet_area(self, name):
        """The cross section filled by particles, which is different from that of the circle."""
        return self._simulation.inlet_area(self._index_of_inlet(name))

    def set_drive_limits(self, solid, max_force, max_torque, envs=None):
        """Of a driven solid. It is free with zero for both, e.g. if it is released by a gripper."""
        index = self._index_of_solid(solid)
        if solid not in self._driven:
            raise Error(f"solid '{solid}' is not driven")
        if not (np.min(max_force) >= 0.0 and np.min(max_torque) >= 0.0):
            raise Error("the limits of a drive must not be negative")
        self._set(self.max_forces, (index,), max_force, envs)
        self._set(self.max_torques, (index,), max_torque, envs)

    # ------ observation, one value for each environment ------
    def energies(self):
        """Kinetic energy and potential energy, which is zero at the origin of the environment."""
        _wait_for_torch()
        return np.array(self._simulation.mechanical_energies())

    def maximum_speeds(self):
        """Of the liquid or granular material, or of the soft body"""
        _wait_for_torch()
        return np.array(self._simulation.maximum_speeds(self._main_body))

    def average_positions(self):
        """Of the same material as :meth:`maximum_speeds`, in the frame of the environment. Not a number if there is none."""
        _wait_for_torch()
        return np.array(self._simulation.average_positions(self._main_body))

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

    def _soft_data(self, name):
        if "soft" not in self._simulation.body_names:
            raise Error("there is no soft body")
        return self._environment_data(name)

    def _contact_data(self, name):
        if not self._has_free_solids:
            raise Error("there are only contact forces for a scene with a free solid")
        return self._environment_data(name)

    def _joint_data(self, name):
        if self._number_of_joints == 0:
            raise Error("there is no joint")
        return self._environment_data(name)

    def _index_of_solid(self, solid):
        if solid not in self._solid_index:
            raise Error(f"there is no solid '{solid}'")
        return self._solid_index[solid]

    def _index_of_inlet(self, name):
        if name not in self._inlet_index:
            raise Error(f"there is no inlet '{name}'")
        return self._inlet_index[name]

    def _check_index(self, env):
        if not (isinstance(env, int) and 0 <= env < self.num_envs):
            raise IndexError(f"there is no environment {env}, the number of environments is {self.num_envs}")
        return env

    def _set(self, array, entry, value, envs):
        values = array.numpy()
        envs = slice(None) if envs is None else [self._check_index(env) for env in np.atleast_1d(envs).tolist()]
        values[(envs,) + entry] = value
        array.assign(values)
