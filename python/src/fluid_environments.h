/* ------------------------------------------------------------------------- *
 *                                SPHinXsys                                  *
 * ------------------------------------------------------------------------- *
 * SPHinXsys (pronunciation: s'finksis) is an acronym from Smoothed Particle *
 * Hydrodynamics for industrial compleX systems. It provides C++ APIs for    *
 * physical accurate simulation and aims to model coupled industrial dynamic *
 * systems including fluid, solid, multi-body dynamics and beyond with SPH   *
 * (smoothed particle hydrodynamics), a meshless computational method using  *
 * particle discretization.                                                  *
 *                                                                           *
 * SPHinXsys is partially funded by German Research Foundation               *
 * (Deutsche Forschungsgemeinschaft) DFG HU1527/6-1, HU1527/10-1,            *
 *  HU1527/12-1 and HU1527/12-4.                                             *
 *                                                                           *
 * Portions copyright (c) 2017-2025 Technical University of Munich and       *
 * the authors' affiliations.                                                *
 *                                                                           *
 * Licensed under the Apache License, Version 2.0 (the "License"); you may   *
 * not use this file except in compliance with the License. You may obtain a *
 * copy of the License at http://www.apache.org/licenses/LICENSE-2.0.        *
 *                                                                           *
 * ------------------------------------------------------------------------- */
/**
 * @file 	fluid_environments.h
 * @brief 	A liquid or a granular material and moving solids in many environments, for the Python interface.
 * @details The numerical methods are fixed here, so that only this class is compiled for the device.
 * @author	Chi Zhang and Xiangyu Hu
 */

#ifndef FLUID_ENVIRONMENTS_H
#define FLUID_ENVIRONMENTS_H

#include "base_geometry.h"

#include <cstdint>
#include <memory>
#include <string>

namespace SPH
{
struct SolidDescription
{
    std::string name;
    SharedPtr<Shape> shape;
    bool is_moving = false;
    Vecd center = Vecd::Zero(); /**< of the rotation */
    Real density = 0.0;         /**< positive for a free body, which is moved by the liquid and the gravity */
    Real max_force = 0.0;       /**< of the drive of a moving body with a density */
    Real max_torque = 0.0;
};

struct JointDescription
{
    std::string type; /**< "fixed", "hinge", "slider" or "ball" */
    std::string child, parent; /**< without a parent, the child is connected to the frame of the environment */
    Vecd position = Vecd::Zero(), axis = Vecd::UnitZ();
    Real damping = 0.0;
};

struct InletDescription
{
    std::string name;
    Vecd position = Vecd::Zero(), direction = Vecd::UnitX();
    Real radius = 0.0, volume = 0.0, speed = 0.0;
};

/** An elastic body, without a shape there is none. */
struct SoftBodyDescription
{
    SharedPtr<Shape> shape;
    SharedPtr<Shape> fixed; /**< the particles in it do not move, optional */
    Real density = 1000.0, youngs_modulus = 0.0, poisson_ratio = 0.45;
    Real friction = 0.5; /**< coefficient for the contact with solids */
    Real damping = 1.0;  /**< of the deformation, from 0 to 1 */
};

/** Everything is given in the frame of one environment. */
struct SceneDescription
{
    BoundingBoxd bounds; /**< enclose everything in the environment, also moved containers and spilled liquid */
    Real spacing = 0.0;
    UnsignedInt environments = 1;
    Real gap = 0.0;
    SharedPtr<Shape> fluid; /**< or the granular material, not required with an inlet */
    Real density = 1000.0;
    Real max_speed = 1.0; /**< expected maximum, the speed of sound is 10 times of it */
    Real viscosity = 0.0; /**< dynamic viscosity */
    bool is_granular = false; /**< instead of a liquid, elastic below the yield stress of Drucker and Prager */
    Real friction_angle = 0.0, cohesion = 0.0, poisson_ratio = 0.3;
    SoftBodyDescription soft_body;
    Vecd gravity = Vecd(0.0, 0.0, -9.81);
    StdVec<SolidDescription> solids;
    StdVec<JointDescription> joints;
    StdVec<InletDescription> inlets;
    StdVec<BoundingBoxd> outlets;
    bool has_forces = false; /**< compute the forces of the liquid on the solids */
    Real friction = 0.3;     /**< coefficient for contacts of free solids */
};

/** Describes data in the memory of the device or of the host, without owning it. */
struct DataDescription
{
    void *data = nullptr;
    bool is_integer = false;
    int bytes = 0;      /**< of one number */
    int device_id = -1; /**< CUDA device, -1 for the host */
    std::vector<std::int64_t> shape, strides; /**< in numbers */

    size_t size() const;
};
/** Contiguous data in the order of the last index first. Waits for the kernels launched before. */
void copyToHost(const DataDescription &view, void *host_data);
void copyFromHost(const DataDescription &view, const void *host_data);

/** Thrown if the simulation of some environments is not possible any more. These can be reset. */
class DivergenceError : public std::exception
{
    std::string message_;

  public:
    StdVec<UnsignedInt> environments_;
    explicit DivergenceError(const StdVec<UnsignedInt> &environments);
    const char *what() const noexcept override { return message_.c_str(); };
};

/**
 * @class FluidEnvironments
 * @brief Not to be used by several threads at the same time.
 */
class FluidEnvironments
{
    class Implementation;
    std::unique_ptr<Implementation> implementation_;

  public:
    explicit FluidEnvironments(const SceneDescription &scene);
    ~FluidEnvironments();

    /** Advance all environments by the same time. */
    void step(double duration);
    /** Required after changing positions. Done automatically after restoring a state. */
    void update();
    /** The state 0 is the initial one. Returns the number of the state. */
    size_t saveState();
    void overwriteState(size_t state);
    void restore(const StdVec<UnsignedInt> &environments, size_t state = 0);

    /** Data of the particles. The body is "fluid", "soft" or "solids". The particles are sorted during the simulation. */
    DataDescription particleData(const std::string &body, const std::string &name);
    /** Those which exist in the scene. */
    StdVec<std::string> bodyNames() const;
    StdVec<std::string> particleDataNames(const std::string &body);
    /** A copy for each environment with a fixed order of the particles, positions are in the frame of the environment.
     *  With inlets or outlets, it includes those which are not active, whose values are zero except for the position.
     *  It is overwritten by the next call with the same body and name. */
    DataDescription orderedParticleData(const std::string &body, const std::string &name);
    /** "Gravity", "Origin", and for the solids "Velocity", "AngularVelocity", "Translation" and "Rotation",
     *  with the forces also "AverageForce" and "AverageTorque" of the last step,
     *  with free solids also "ContactAverageForce" and "ContactAverageTorque",
     *  with a soft body "SoftAverageForce" and "SoftAverageTorque",
     *  for the drives "DriveAverageForce" and "DriveAverageTorque", and "TargetVelocity" and "TargetAngularVelocity",
     *  and with one value for each joint "JointAverageForce" and "JointAverageTorque".
     *  "InletSpeed" has one value for each inlet. "Mass" and "Inertia" can also be changed, they are zero for solids which are not free. */
    DataDescription environmentData(const std::string &name);

    /** One value for each environment. */
    StdVec<Real> mechanicalEnergies();
    StdVec<Real> maximumSpeeds(const std::string &body);
    StdVec<Vecd> averagePositions(const std::string &body);
    StdVec<Real> environmentTimes();

    double time() const;
    Real spacing() const;
    Real soundSpeed() const;
    size_t advectionSteps() const;
    size_t acousticSteps() const;
    UnsignedInt environments() const;
    UnsignedInt particles(const std::string &body) const; /**< for each environment, including those not active */
    /** The cross section for computing the flow rate from the speed. */
    Real inletArea(UnsignedInt inlet) const;
    const StdVec<SolidDescription> &solids() const;
    void writeVtp(const std::string &folder);
};
} // namespace SPH
#endif // FLUID_ENVIRONMENTS_H
