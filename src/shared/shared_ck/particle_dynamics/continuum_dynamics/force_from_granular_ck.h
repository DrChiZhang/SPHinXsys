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
 * @file 	force_from_granular_ck.h
 * @brief 	The force of a granular material on a structure.
 * @details The opposite of the forces in PlasticAcousticStep1stHalf and PlasticAcousticStep2ndHalf with wall,
 * so that friction is included and the momentum is conserved.
 * @author	Chi Zhang and Xiangyu Hu
 */

#ifndef FORCE_FROM_GRANULAR_CK_H
#define FORCE_FROM_GRANULAR_CK_H

#include "continuum_integration_2nd_ck.hpp"
#include "force_on_structure.hpp"

namespace SPH
{
namespace continuum_dynamics
{
template <typename...>
class ForceFromGranularCK;

template <class RiemannSolverType, typename... Parameters>
class ForceFromGranularCK<Contact<WithUpdate, RiemannSolverType, Parameters...>>
    : public FSI::ForceFromFluid<NoKernelCorrectionCK, Parameters...>
{
    using BaseForce = FSI::ForceFromFluid<NoKernelCorrectionCK, Parameters...>;
    using RiemannKernel = typename RiemannSolverType::ComputingKernel;

  public:
    template <class ContactRelationType>
    explicit ForceFromGranularCK(ContactRelationType &contact_relation)
        : BaseForce(contact_relation, "ForceFromGranular"),
          contact_material_(DynamicCast<PlasticContinuum>(this, this->contact_body_->getMatterMaterial())),
          contact_riemann_solver_(contact_material_, contact_material_),
          dv_n_(this->particles_->template getVariableByName<Vecd>("NormalDirection")),
          dv_contact_stress_(this->contact_particles_->template getVariableByName<Mat3d>("StressTensor3D")){};
    virtual ~ForceFromGranularCK() {};

    class InteractKernel : public BaseForce::InteractKernel
    {
      public:
        template <class ExecutionPolicy, class EncloserType>
        InteractKernel(const ExecutionPolicy &ex_policy, EncloserType &encloser)
            : BaseForce::InteractKernel(ex_policy, encloser),
              riemann_(ex_policy, encloser.contact_riemann_solver_),
              n_(encloser.dv_n_->DelegatedData(ex_policy)),
              contact_stress_(encloser.dv_contact_stress_->DelegatedData(ex_policy)){};

        void interact(size_t index_i, Real dt = 0.0)
        {
            Vecd force = Vecd::Zero();
            for (auto n = this->FirstNeighbor(index_i); n != this->LastNeighbor(index_i); ++n)
            {
                UnsignedInt index_j = this->neighbor_index_[n];
                Vecd e_ij = this->e_ij(index_i, index_j);
                Real u_jump = 2.0 * (this->contact_vel_[index_j] - this->vel_ave_[index_i]).dot(n_[index_i]);
                force += (2.0 * degradeToMatd(contact_stress_[index_j]) * e_ij -
                          riemann_.DissipativePJump(index_j, index_i, u_jump) * n_[index_i]) *
                         this->dW_ij(index_i, index_j) * this->contact_Vol_[index_j];
            }
            this->force_from_fluid_[index_i] = force * this->Vol_[index_i];
        };

      protected:
        RiemannKernel riemann_;
        Vecd *n_;
        Mat3d *contact_stress_;
    };

  protected:
    PlasticContinuum &contact_material_;
    RiemannSolverType contact_riemann_solver_;
    DiscreteVariable<Vecd> *dv_n_;
    DiscreteVariable<Mat3d> *dv_contact_stress_;
};
} // namespace continuum_dynamics
} // namespace SPH
#endif // FORCE_FROM_GRANULAR_CK_H
