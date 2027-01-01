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
 *  HU1527/12-1 and HU1527/12-4                                              *
 *                                                                           *
 * Portions copyright (c) 2017-2022 Technical University of Munich and       *
 * the authors' affiliations.                                                *
 *                                                                           *
 * Licensed under the Apache License, Version 2.0 (the "License"); you may   *
 * not use this file except in compliance with the License. You may obtain a *
 * copy of the License at http://www.apache.org/licenses/LICENSE-2.0.        *
 *                                                                           *
 * ------------------------------------------------------------------------- */
/**
 * @file 	rigid_body_system.h
 * @brief 	Dynamics of single rigid bodies, each connected to the ground by a joint.
 * @details Chains of bodies are not supported, use Simbody (SPHINXSYS_USE_SIMBODY) for them.
 * @author	Chi Zhang and Xiangyu Hu
 */
#ifndef RIGID_BODY_SYSTEM_H
#define RIGID_BODY_SYSTEM_H

#include "base_rigid_body_system.h"

#include <Eigen/Geometry>
#include <limits>

namespace SPH
{
class IOEnvironment;

/**
 * @brief Free directions of the joint and the order of its coordinates.
 * @details The axes are those of the joint frame, which is fixed in the ground.
 */
enum class JointType
{
    Weld,   /**< none */
    Pin,    /**< rotation about z */
    Slider, /**< translation along x */
    Planar, /**< rotation about z, translations along x and y */
    Free    /**< rotations about x, y, z, translations along x, y, z */
};

struct RigidBodyMassProperties
{
    Real mass_;
    Vec3d mass_center_; /**< initial location in the ground frame */
    Mat3d inertia_;     /**< about the mass center, in the ground frame at the initial pose */
};

/**
 * @class RigidBodySystem
 * @brief Time integration of rigid bodies under gravity, forces from particles,
 *        joint damping and spring cables.
 * @details The origin of a body is its mass center. The fourth-order Runge-Kutta method is used
 *          with the forces from particles kept constant within a step.
 *          All computation is done in double precision.
 */
class RigidBodySystem : public BaseRigidBodySystem
{
  public:
    RigidBodySystem() : BaseRigidBodySystem() {};
    virtual ~RigidBodySystem() {};
    /** Otherwise, the restart files are in the folder of the latest system. */
    void setIOEnvironment(IOEnvironment &io_environment) { io_environment_ = &io_environment; };

    /** The joint is at the mass center with axes along those of the ground if not specified. */
    UnsignedInt addBody(const std::string &body_name, const RigidBodyMassProperties &mass_properties,
                        JointType joint_type, const Vec3d &joint_location, const Mat3d &joint_axes = Mat3d::Identity());
    UnsignedInt addBody(const std::string &body_name, const RigidBodyMassProperties &mass_properties, JointType joint_type);
    UnsignedInt addBody(RigidBodyPart &body_part, JointType joint_type, const Vec3d &joint_location,
                        const Mat3d &joint_axes = Mat3d::Identity());
    UnsignedInt addBody(RigidBodyPart &body_part, JointType joint_type);
    void setGravity(const Vec3d &gravity) { gravity_ = gravity.cast<double>(); };
    /** Damping force or torque proportional to the velocity of one joint coordinate. */
    void addJointDamping(UnsignedInt body_index, int coordinate, Real damping);
    /** A cable, without force when shorter than the slack length, between a fixed anchor and a point of the body.
     *  The tension is stiffness * stretch * (1 + dissipation * stretch rate) and never negative. */
    void addSpringCable(UnsignedInt body_index, const Vec3d &initial_location_on_body, const Vec3d &anchor,
                        Real stiffness, Real slack_length, Real dissipation = 0.0);
    /** The velocities at the joint; only the components in the free directions are used. */
    void setVelocity(UnsignedInt body_index, const Vec3d &angular_velocity, const Vec3d &velocity);
    /** Larger steps are divided. Only necessary if springs or damping are stiff compared to the acoustic time step. */
    void setMaximumTimeStep(Real maximum_time_step);

    virtual UnsignedInt getBodyIndexByName(const std::string &body_name) override;
    virtual Vec3d getInitialOriginLocation(UnsignedInt body_index) override;
    virtual Vec3d getOriginLocation(UnsignedInt body_index) override;
    virtual RigidBodyState getRigidBodyState(const Vec3d &initial_origin_location, UnsignedInt body_index) override;
    RigidBodyState getRigidBodyState(UnsignedInt body_index);
    virtual void updateForceOnBody(UnsignedInt body_index, const TorqueAndForce &torque_and_force) override;
    virtual Real getSystemTime() override { return Real(time_); };
    virtual void stepBy(Real dt) override;
    virtual void stepTo(Real time) override;
    virtual void writeStateToXml(UnsignedInt iteration_step) override;
    virtual void readStateFromXml(UnsignedInt iteration_step) override;

  protected:
    using Vec3 = Eigen::Vector3d;
    using Mat3 = Eigen::Matrix3d;
    /** At most six joint coordinates, stored without memory allocation. */
    using Coordinates = Eigen::Matrix<double, Eigen::Dynamic, 1, 0, 6, 1>;
    using JointAxes = Eigen::Matrix<double, 3, Eigen::Dynamic, 0, 3, 6>;

    struct MotionState
    {
        Eigen::Quaterniond rotation_ = Eigen::Quaterniond::Identity();
        Vec3 joint_location_; /**< the point of the body initially at the joint */
        Coordinates velocity_;
    };

    struct SpringCable
    {
        Vec3 location_on_body_; /**< relative to the mass center at the initial pose */
        Vec3 anchor_;
        double stiffness_, slack_length_, dissipation_;
    };

    struct Body
    {
        std::string name_;
        double mass_;
        Mat3 inertia_;
        Vec3 initial_mass_center_;
        Vec3 joint_to_center_; /**< at the initial pose */
        JointAxes angular_axes_, linear_axes_;
        Coordinates damping_;
        StdVec<SpringCable> cables_;
        Vec3 torque_ = Vec3::Zero();
        Vec3 force_ = Vec3::Zero();
        MotionState state_;
    };

  public:
    /** The motion, and the forces from particles, of all bodies at a time. */
    class State
    {
        friend class RigidBodySystem;
        double time_ = 0.0;
        StdVec<MotionState> motions_;
        StdVec<Vec3> torques_, forces_;
    };
    State getState() const;
    void setState(const State &state);

  protected:
    struct Kinematics
    {
        Mat3 rotation_;
        Vec3 joint_to_center_, mass_center_;
        Vec3 angular_velocity_, velocity_;
    };

    StdVec<Body> bodies_;
    Vec3 gravity_ = Vec3::Zero();
    double time_ = 0.0;
    double maximum_time_step_ = std::numeric_limits<double>::infinity();

    Body &getBody(UnsignedInt body_index);
    IOEnvironment *io_environment_ = nullptr;
    std::string getRestartFilePath(UnsignedInt iteration_step);
    Kinematics computeKinematics(const Body &body, const MotionState &state) const;
    Coordinates computeJointAcceleration(const Body &body, const MotionState &state) const;
    MotionState advance(const Body &body, const MotionState &initial, const MotionState &rate_state,
                        const Coordinates &acceleration, double dt) const;
    void integrate(Body &body, double dt) const;
    void advanceAllBodies(double dt);
};
} // namespace SPH
#endif // RIGID_BODY_SYSTEM_H
