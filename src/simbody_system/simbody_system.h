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
 * @file 	simbody_system.h
 * @brief 	tbd.
 * @author	Xiangyu Hu
 */
#ifndef SIMBODY_SYSTEM_H
#define SIMBODY_SYSTEM_H

#include "base_rigid_body_system.h"
#include "sphinxsys_entity.h"

namespace SimTK
{
class MultibodySystem;
class SimbodyMatterSubsystem;
class GeneralForceSubsystem;
class Body;
class MobilizedBody;
class State;
class RungeKuttaMersonIntegrator;
} // namespace SimTK
namespace SPH
{
class RealBody;
class Shape;
class SimbodySystem;
class SimbodyStateEngine;

using SolidBodyPartForSimbodyCK = RigidBodyPart;
using SimbodyState = RigidBodyState;

/**
 * @class SimbodySystem
 * @brief Rigid bodies solved by Simbody. Necessary only for chains of bodies.
 */
class SimbodySystem : public BaseRigidBodySystem
{
  public:
    SimbodySystem();
    virtual ~SimbodySystem();
    virtual void writeStateToXml(UnsignedInt iteration_step) override;
    virtual void readStateFromXml(UnsignedInt iteration_step) override;
    std::string createRigidBody(SolidBodyPartForSimbodyCK &simbody_part);
    SimTK::MobilizedBody &createMobilizedBody(
        const std::string &body_name, const std::string &parent_name, const std::string &mobilizer_type);
    void addUniformGravity(const Vec3d &gravity_vector);
    void updateForceOnBody(SimTK::MobilizedBody &mobilized_body, const TorqueAndForce &torque_and_force);
    virtual void updateForceOnBody(UnsignedInt body_index, const TorqueAndForce &torque_and_force) override;
    void setUForMobilizedPlanar(const std::string &body_name, const Vec2d &velocity, Real angular_velocity);
    void setUForMobilizedPin(const std::string &body_name, Real angular_velocity);
    virtual UnsignedInt getBodyIndexByName(const std::string &body_name) override;
    void initializeStateForIntegrator(Real accuracy = 1e-3, bool allow_interpolation = false);
    void checkInitialSimbodyState();
    virtual RigidBodyState getRigidBodyState(const Vec3d &initial_origin_location, UnsignedInt body_index) override;
    virtual Vec3d getInitialOriginLocation(UnsignedInt body_index) override;
    virtual Vec3d getOriginLocation(UnsignedInt body_index) override;
    virtual Real getSystemTime() override;
    virtual void stepTo(Real time) override;
    virtual void stepBy(Real dt) override;

  protected:
    class Impl;
    std::unique_ptr<Impl> impl_;
    EntityManager config_manager_;
};
} // namespace SPH
#endif // SIMBODY_SYSTEM_H