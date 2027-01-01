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
 * @file 	base_rigid_body_system.h
 * @brief 	Interface between particles and the dynamics of rigid bodies.
 * @details The particles give the total torque and force on each body,
 *          and get the pose, velocity and acceleration of the body in return.
 * @author	Chi Zhang and Xiangyu Hu
 */
#ifndef BASE_RIGID_BODY_SYSTEM_H
#define BASE_RIGID_BODY_SYSTEM_H

#include "base_body_part.h"
#include "base_data_type.h"

#include <string>
#include <utility>

namespace SPH
{
/** The torque is with respect to the origin of the body. */
using TorqueAndForce = std::pair<Vec3d, Vec3d>;

/**
 * @struct RigidBodyState
 * @brief The motion of a body, all in the ground frame.
 * @details The rotation is with respect to the initial orientation.
 */
struct RigidBodyState
{
    Vec3d initial_origin_location_;
    Vec3d origin_location_, origin_velocity_, origin_acceleration_;
    Vec3d angular_velocity_, angular_acceleration_;
    Mat3d rotation_;

    RigidBodyState()
        : initial_origin_location_(Vec3d::Zero()), origin_location_(Vec3d::Zero()),
          origin_velocity_(Vec3d::Zero()), origin_acceleration_(Vec3d::Zero()),
          angular_velocity_(Vec3d::Zero()), angular_acceleration_(Vec3d::Zero()),
          rotation_(Mat3d::Identity()) {};

    void findStationLocationVelocityAndAccelerationInGround(
        const Vec3d &initial_location, const Vec3d &initial_normal,
        Vec3d &locationOnGround, Vec3d &velocityInGround,
        Vec3d &accelerationInGround, Vec3d &normalInGround)
    {
        Vec3d temp_location = rotation_ * (initial_location - initial_origin_location_);
        locationOnGround = origin_location_ + temp_location;

        Vec3d temp_velocity = angular_velocity_.cross(temp_location);
        velocityInGround = origin_velocity_ + temp_velocity;
        accelerationInGround = origin_acceleration_ +
                               angular_acceleration_.cross(temp_location) +
                               angular_velocity_.cross(temp_velocity);
        normalInGround = rotation_ * initial_normal;
    }
};

template <>
struct ZeroData<RigidBodyState>
{
    static inline const RigidBodyState value = RigidBodyState();
};

/**
 * @class RigidBodyPart
 * @brief The particles moving with a rigid body, which give its mass properties.
 */
class RigidBodyPart : public BodyRegionByParticle
{
  public:
    RigidBodyPart(SPHBody &body, Shape &body_part_shape);
    virtual ~RigidBodyPart() {};

    Vec3d getInitialMassCenter() const { return initial_mass_center_; };
    /** Diagonal components of the inertia about the mass center for unit mass. */
    Vec3d getInertiaMoments() const { return inertia_moments_; };
    /** The components xy, xz and yz of the inertia about the mass center for unit mass. */
    Vec3d getInertiaProducts() const { return inertia_products_; };
    Real getTotalMass() const { return total_mass_; };

  protected:
    Real min_spacing_sqr_;
    Real total_mass_;
    Vec3d initial_mass_center_;
    Vec3d inertia_moments_;
    Vec3d inertia_products_;
    Real rho0_;
    Real *Vol_;
    Vecd *pos_;
};

/**
 * @class BaseRigidBodySystem
 * @brief What the particle dynamics need to know from a solver for rigid bodies.
 * @details Bodies are addressed by index only. Independent copies of a scene
 *          are just further bodies in the same system.
 */
class BaseRigidBodySystem
{
  public:
    BaseRigidBodySystem() {};
    virtual ~BaseRigidBodySystem() {};

    virtual UnsignedInt getBodyIndexByName(const std::string &body_name) = 0;
    virtual Vec3d getInitialOriginLocation(UnsignedInt body_index) = 0;
    virtual Vec3d getOriginLocation(UnsignedInt body_index) = 0;
    virtual RigidBodyState getRigidBodyState(const Vec3d &initial_origin_location, UnsignedInt body_index) = 0;
    /** The torque and force are kept until the next update. */
    virtual void updateForceOnBody(UnsignedInt body_index, const TorqueAndForce &torque_and_force) = 0;
    virtual Real getSystemTime() = 0;
    virtual void stepBy(Real dt) = 0;
    virtual void stepTo(Real time) = 0;
    virtual void writeStateToXml(UnsignedInt iteration_step) = 0;
    virtual void readStateFromXml(UnsignedInt iteration_step) = 0;
};
} // namespace SPH
#endif // BASE_RIGID_BODY_SYSTEM_H
