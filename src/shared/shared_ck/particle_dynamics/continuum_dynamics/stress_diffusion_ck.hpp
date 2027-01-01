#ifndef STRESS_DIFFUSION_CK_HPP
#define STRESS_DIFFUSION_CK_HPP

#include "stress_diffusion_ck.h"

namespace SPH
{
namespace continuum_dynamics
{
//=================================================================================================//
template <typename... Parameters>
template <class DynamicsIdentifier>
StressDiffusionCK<Inner<Parameters...>>::StressDiffusionCK(DynamicsIdentifier &identifier)
    : PlasticAcousticStep<Interaction<Inner<Parameters...>>>(identifier),
      dv_phi_(DynamicCast<PlasticContinuum>(this, this->plastic_continuum_).getFrictionAngle()),
      dv_smoothing_length_(this->getSPHAdaptation().ReferenceSmoothingLength()),
      dv_sound_speed_(this->plastic_continuum_.ReferenceSoundSpeed()){};
//=================================================================================================//
template <typename... Parameters>
template <class ExecutionPolicy, class EncloserType>
StressDiffusionCK<Inner<Parameters...>>::
    InteractKernel::InteractKernel(const ExecutionPolicy &ex_policy, EncloserType &encloser)
    : BaseInteraction::InteractKernel(ex_policy, encloser),
      constitute_(ex_policy, encloser.plastic_continuum_),
      zeta_(encloser.dv_zeta_), phi_(encloser.dv_phi_),
      smoothing_length_(encloser.dv_smoothing_length_), sound_speed_(encloser.dv_sound_speed_),
      mass_(encloser.dv_mass_->DelegatedData(ex_policy)), Vol_(encloser.dv_Vol_->DelegatedData(ex_policy)),
      force_prior_(encloser.dv_force_prior_->DelegatedData(ex_policy)),
      stress_tensor_3D_(encloser.dv_stress_tensor_3D_->DelegatedData(ex_policy)),
      stress_rate_3D_(encloser.dv_stress_rate_3D_->DelegatedData(ex_policy)){};
//=================================================================================================//
template <typename... Parameters>
void StressDiffusionCK<Inner<Parameters...>>::
    InteractKernel::interact(size_t index_i, Real dt)
{
    Vecd acc_prior_i = force_prior_[index_i] / this->mass_[index_i];
    Vecd gravity_direction = acc_prior_i / (acc_prior_i.norm() + TinyReal);
    Real lateral_ratio = 1 - math::sin(phi_); // of the stress at rest
    Mat3d reference_stress = lateral_ratio * Mat3d::Identity() +
                             (1 - lateral_ratio) * upgradeToMat3d(Matd(gravity_direction * gravity_direction.transpose()));
    Real density = constitute_.getDensity();
    Mat3d diffusion_stress_rate = Mat3d::Zero();
    Mat3d diffusion_stress = Mat3d::Zero();
    for (auto n = this->FirstNeighbor(index_i); n != this->LastNeighbor(index_i); ++n)
    {
        UnsignedInt index_j = this->neighbor_index_[n];
        Real r_ij = this->vec_r_ij(index_i, index_j).norm();
        Real dW_ijV_j = this->dW_ij(index_i, index_j) * Vol_[index_j];
        Real reference_difference = density * acc_prior_i.dot(this->vec_r_ij(index_i, index_j)); // compression is negative
        diffusion_stress = stress_tensor_3D_[index_i] - stress_tensor_3D_[index_j] + reference_difference * reference_stress;
        diffusion_stress_rate += 2 * zeta_ * smoothing_length_ * sound_speed_ *
                                 diffusion_stress * r_ij * dW_ijV_j / (r_ij * r_ij + 0.01 * smoothing_length_);
    }
    stress_rate_3D_[index_i] = diffusion_stress_rate;
};
} // namespace continuum_dynamics
} // namespace SPH
#endif // STRESS_DIFFUSION_CK_HPP
