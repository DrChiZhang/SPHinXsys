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
 * @file 	solid_constraint.h
 * @brief 	Here, we define the algorithm classes for solid dynamics.
 * @details We consider here a weakly compressible solids.
 * @author	Chi Zhang and Xiangyu Hu
 */

#ifndef SOLID_CONSTRAINT_H
#define SOLID_CONSTRAINT_H

#include "general_constraint_ck.h"
#include "general_reduce_ck.h"
#include "base_rigid_body_system.h"
namespace SPH
{
namespace solid_dynamics
{
template <class DynamicsIdentifier>
class ConstraintByRigidBodyCK : public BaseLocalDynamics<DynamicsIdentifier>
{
  public:
    explicit ConstraintByRigidBodyCK(DynamicsIdentifier &identifier, BaseRigidBodySystem &rigid_body_system);
    virtual ~ConstraintByRigidBodyCK() {};
    virtual void setupDynamics(Real dt = 0.0) override;
    SingleVariable<RigidBodyState> *svRigidBodyState() { return sv_rigid_body_state_; };

    class UpdateKernel
    {
      public:
        template <class ExecutionPolicy, class EncloserType>
        UpdateKernel(const ExecutionPolicy &ex_policy, EncloserType &encloser);
        void update(size_t index_i, Real dt = 0.0);

      protected:
        Vecd *pos_, *pos0_, *vel_;
        Vecd *n_, *n0_, *acc_;
        RigidBodyState *rigid_body_state_;
    };

  protected:
    BaseRigidBodySystem &rigid_body_system_;
    UnsignedInt body_index_;
    DiscreteVariable<Vecd> *dv_pos_, *dv_pos0_, *dv_vel_;
    DiscreteVariable<Vecd> *dv_n_, *dv_n0_, *dv_acc_;
    SingleVariable<RigidBodyState> *sv_rigid_body_state_;
    Vec3d initial_origin_location_;
};
using ConstraintBodyByRigidBodyCK = ConstraintByRigidBodyCK<SPHBody>;
using ConstraintBodyPartByRigidBodyCK = ConstraintByRigidBodyCK<BodyPartByParticle>;

template <class DynamicsIdentifier>
class TotalForceForRigidBodyCK
    : public BaseLocalDynamicsReduce<ReduceSum<TorqueAndForce>, DynamicsIdentifier>
{

  public:
    TotalForceForRigidBodyCK(DynamicsIdentifier &identifier, BaseRigidBodySystem &rigid_body_system);

    virtual ~TotalForceForRigidBodyCK() {};
    virtual void setupDynamics(Real dt = 0.0) override;

    class ReduceKernel
    {
      public:
        template <class ExecutionPolicy, class EncloserType>
        ReduceKernel(const ExecutionPolicy &ex_policy, EncloserType &encloser);
        TorqueAndForce reduce(size_t index_i, Real dt = 0.0);

      protected:
        Vecd *force_, *force_prior_, *pos_;
        Vec3d *current_origin_location_;
    };

  protected:
    BaseRigidBodySystem &rigid_body_system_;
    UnsignedInt body_index_;
    DiscreteVariable<Vecd> *dv_force_, *dv_force_prior_, *dv_pos_;
    SingleVariable<Vec3d> *sv_current_origin_location_;
};
using TotalForceOnBodyForRigidBodyCK = TotalForceForRigidBodyCK<SPHBody>;
using TotalForceOnBodyPartForRigidBodyCK = TotalForceForRigidBodyCK<BodyPartByParticle>;

// previous names
using ConstraintBodyBySimBodyCK = ConstraintBodyByRigidBodyCK;
using ConstraintBodyPartBySimBodyCK = ConstraintBodyPartByRigidBodyCK;
using TotalForceOnBodyForSimBodyCK = TotalForceOnBodyForRigidBodyCK;
using TotalForceOnBodyPartForSimBodyCK = TotalForceOnBodyPartForRigidBodyCK;
} // namespace solid_dynamics
} // namespace SPH
#endif // SOLID_CONSTRAINT_H
