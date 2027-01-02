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
 * @file 	environment_soft_body.h
 * @brief 	Accurate displacement of soft bodies in many environments with single precision.
 */

#ifndef ENVIRONMENT_SOFT_BODY_H
#define ENVIRONMENT_SOFT_BODY_H

#include "environments.h"
#include "interaction_ck.hpp"

namespace SPH
{
/**
 * @class EnvironmentDeformationCK
 * @brief The deformation gradient from the displacement since the initial configuration.
 * @details It is the same linear operator as that of solid_dynamics::StructureIntegration2ndHalf for the velocity,
 * so that it only removes the accumulated errors of rounding. To be defined after the correction matrix.
 */
template <typename...>
class EnvironmentDeformationCK;

template <typename... Parameters>
class EnvironmentDeformationCK<Inner<Parameters...>> : public Interaction<Inner<Parameters...>>
{
    using BaseInteraction = Interaction<Inner<Parameters...>>;

  public:
    template <class DynamicsIdentifier>
    explicit EnvironmentDeformationCK(DynamicsIdentifier &identifier)
        : BaseInteraction(identifier),
          dv_Vol_(this->particles_->template getVariableByName<Real>("VolumetricMeasure")),
          dv_displacement_(this->particles_->template getVariableByName<Vecd>("Displacement")),
          dv_increment_(this->particles_->template getVariableByName<Vecd>("DisplacementIncrement")),
          dv_B_(this->particles_->template getVariableByName<Matd>("LinearCorrectionMatrix")),
          dv_F_(this->particles_->template getVariableByName<Matd>("DeformationGradient")) {};
    virtual ~EnvironmentDeformationCK() {};

    class InteractKernel : public BaseInteraction::InteractKernel
    {
      public:
        template <class ExecutionPolicy, class EncloserType>
        InteractKernel(const ExecutionPolicy &ex_policy, EncloserType &encloser)
            : BaseInteraction::InteractKernel(ex_policy, encloser),
              Vol0_(encloser.dv_Vol_->DelegatedData(ex_policy)),
              displacement_(encloser.dv_displacement_->DelegatedData(ex_policy)),
              increment_(encloser.dv_increment_->DelegatedData(ex_policy)),
              B_(encloser.dv_B_->DelegatedData(ex_policy)), F_(encloser.dv_F_->DelegatedData(ex_policy)) {};

        void interact(size_t index_i, Real dt = 0.0)
        {
            Matd sum = Matd::Zero();
            for (auto n = this->FirstNeighbor(index_i); n != this->LastNeighbor(index_i); ++n)
            {
                UnsignedInt index_j = this->neighbor_index_[n];
                Vecd nablaW_ijV_j = this->nablaW_ij(index_i, index_j) * Vol0_[index_j];
                Vecd large = displacement_[index_i] - displacement_[index_j];
                Vecd small = increment_[index_i] - increment_[index_j];
                sum -= Vecd(large + small) * nablaW_ijV_j.transpose();
            }
            F_[index_i] = Matd::Identity() + sum * B_[index_i];
        };

      protected:
        Real *Vol0_;
        Vecd *displacement_, *increment_;
        Matd *B_, *F_;
    };

  protected:
    DiscreteVariable<Real> *dv_Vol_;
    DiscreteVariable<Vecd> *dv_displacement_, *dv_increment_;
    DiscreteVariable<Matd> *dv_B_, *dv_F_;
};

/**
 * @class EnvironmentDisplacementCK
 * @brief Integrates the displacement of the particles of a soft body, and gets their position from it.
 * @details The position in the whole system has a large rounding error in environments far from the origin,
 * and the deformation gradient, which is about one, does not change by small increments. Together, a soft body at rest
 * creeps in single precision. Here, the displacement has a small part, which is added to the large one
 * only now and then. "LocalPosition" is the position in the frame of the environment.
 * To be used together with the two halves of the structure integration:
 * addHalfStep() before the first half, and finishStep() after the second one. The particles must not be sorted.
 */
template <class ExecutionPolicy>
class EnvironmentDisplacementCK
{
    Environments &environments_;
    BaseParticles &particles_;
    DiscreteVariable<Vecd> *dv_displacement_, *dv_increment_, *dv_local_position_, *dv_initial_;

  public:
    /** To be defined at the initial state, after the environments have been defined for the body. */
    EnvironmentDisplacementCK(SPHBody &sph_body, Environments &environments)
        : environments_(environments), particles_(sph_body.getBaseParticles()),
          dv_displacement_(particles_.template registerStateVariable<Vecd>("Displacement", Vecd(Vecd::Zero()))),
          dv_increment_(particles_.template registerStateVariable<Vecd>("DisplacementIncrement", Vecd(Vecd::Zero()))),
          dv_local_position_(particles_.template registerStateVariable<Vecd>("LocalPosition")),
          dv_initial_(particles_.template registerStateVariable<Vecd>("InitialLocalPosition"))
    {
        UnsignedInt *environment_id = environments_.dvEnvironmentID(particles_)->Data();
        Vecd *pos = particles_.template getVariableByName<Vecd>("Position")->Data();
        for (UnsignedInt i = 0; i != particles_.TotalRealParticles(); ++i)
            dv_local_position_->Data()[i] = dv_initial_->Data()[i] = pos[i] - environments_.dvOrigin()->Data()[environment_id[i]];
    };

    void addHalfStep(Real dt)
    {
        Vecd *increment = dv_increment_->DelegatedData(ExecutionPolicy{});
        Vecd *vel = particles_.template getVariableByName<Vecd>("Velocity")->DelegatedData(ExecutionPolicy{});
        generic_for(ExecutionPolicy{}, IndexRange(0, particles_.TotalRealParticles()),
                    [=](size_t i)
                    { increment[i] += Real(0.5) * dt * vel[i]; });
    };

    void finishStep(Real dt)
    {
        UnsignedInt *environment_id = environments_.dvEnvironmentID(particles_)->DelegatedData(ExecutionPolicy{});
        Vecd *origin = environments_.dvOrigin()->DelegatedData(ExecutionPolicy{});
        Vecd *displacement = dv_displacement_->DelegatedData(ExecutionPolicy{});
        Vecd *increment = dv_increment_->DelegatedData(ExecutionPolicy{});
        Vecd *local_position = dv_local_position_->DelegatedData(ExecutionPolicy{});
        Vecd *initial = dv_initial_->DelegatedData(ExecutionPolicy{});
        Vecd *pos = particles_.template getVariableByName<Vecd>("Position")->DelegatedData(ExecutionPolicy{});
        Vecd *vel = particles_.template getVariableByName<Vecd>("Velocity")->DelegatedData(ExecutionPolicy{});
        generic_for(ExecutionPolicy{}, IndexRange(0, particles_.TotalRealParticles()),
                    [=](size_t i)
                    {
                        increment[i] += Real(0.5) * dt * vel[i];
                        local_position[i] = initial[i] + Vecd(displacement[i] + increment[i]);
                        pos[i] = origin[environment_id[i]] + local_position[i];
                    });
    };

    /** Adds the small part to the large one, and keeps what is lost by rounding. */
    void mergeIncrement()
    {
        Vecd *displacement = dv_displacement_->DelegatedData(ExecutionPolicy{});
        Vecd *increment = dv_increment_->DelegatedData(ExecutionPolicy{});
        generic_for(ExecutionPolicy{}, IndexRange(0, particles_.TotalRealParticles()),
                    [=](size_t i)
                    {
                        const Vecd sum = displacement[i] + increment[i];
                        increment[i] -= Vecd(sum - displacement[i]);
                        displacement[i] = sum;
                    });
    };
};
} // namespace SPH
#endif // ENVIRONMENT_SOFT_BODY_H
