#ifndef ACOUSTIC_STEP_1ST_HALF_HPP
#define ACOUSTIC_STEP_1ST_HALF_HPP

#include "acoustic_step_1st_half.h"

#include "weakly_compressible_fluid.hpp"

namespace SPH
{
namespace fluid_dynamics
{
//=================================================================================================//
template <class BaseInteractionType>
template <class DynamicsIdentifier>
AcousticStep<BaseInteractionType>::AcousticStep(DynamicsIdentifier &identifier)
    : BaseInteractionType(identifier),
      dv_rho_(this->particles_->template getVariableByName<Real>("Density")),
      dv_mass_(this->particles_->template getVariableByName<Real>("Mass")),
      dv_p_(this->particles_->template registerStateVariable<Real>("Pressure")),
      dv_compression_(this->particles_->template registerStateVariable<Real>("Compression", Real(1))),
      dv_compression_rate_(this->particles_->template registerStateVariable<Real>("CompressionRate")),
      dv_vel_(this->particles_->template registerStateVariable<Vecd>("Velocity")),
      dv_dpos_(this->particles_->template getVariableByName<Vecd>("Displacement")),
      dv_force_(this->particles_->template registerStateVariable<Vecd>("Force")),
      dv_force_prior_(this->particles_->template registerStateVariable<Vecd>("ForcePrior"))
{
    //----------------------------------------------------------------------
    //		add evolving variables
    //----------------------------------------------------------------------
    this->particles_->template addEvolvingVariable<Vecd>("Velocity");
    this->particles_->template addEvolvingVariable<Real>("Mass");
    this->particles_->template addEvolvingVariable<Vecd>("Force");
    this->particles_->template addEvolvingVariable<Vecd>("ForcePrior");
    this->particles_->template addEvolvingVariable<Real>("Compression");
    this->particles_->template addEvolvingVariable<Real>("CompressionRate");
    //----------------------------------------------------------------------
    //		add output particle data
    //----------------------------------------------------------------------
    this->particles_->template addVariableToWrite<Vecd>("Velocity");
}
//=================================================================================================//
template <class RiemannSolverType, class KernelCorrectionType, typename... Parameters>
template <class DynamicsIdentifier>
AcousticStep1stHalf<Inner<OneLevel, RiemannSolverType, KernelCorrectionType, Parameters...>>::
    AcousticStep1stHalf(DynamicsIdentifier &identifier)
    : AcousticStep<Interaction<Inner<Parameters...>>>(identifier),
      kernel_correction_(this->particles_),
      fluid_(DynamicCast<FluidType>(this, this->sph_body_->getMatterMaterial())),
      riemann_solver_(this->fluid_, this->fluid_)
{
    static_assert(std::is_base_of<KernelCorrection, KernelCorrectionType>::value,
                  "KernelCorrection is not the base of KernelCorrectionType!");

    if constexpr (is_neighbor_state_compact_)
    {
        UnsignedInt size = this->particles_->ParticlesBound();
        dv_position_and_volume_ = makeUnique<DiscreteVariable<VectorAndScalar>>("PositionAndVolume", size, VectorAndScalar());
        dv_compact_correction_ = makeUnique<DiscreteVariable<CompactSymmetricMatrix>>("CompactCorrection", size, CompactSymmetricMatrix());
    }
}
//=================================================================================================//
template <class RiemannSolverType, class KernelCorrectionType, typename... Parameters>
template <class ExecutionPolicy, class EncloserType>
AcousticStep1stHalf<Inner<OneLevel, RiemannSolverType, KernelCorrectionType, Parameters...>>::
    InitializeKernel::InitializeKernel(const ExecutionPolicy &ex_policy, EncloserType &encloser)
    : eos_(ex_policy, encloser.fluid_),
      rho_(encloser.dv_rho_->DelegatedDataView(ex_policy)),
      p_(encloser.dv_p_->DelegatedDataView(ex_policy)),
      compression_(encloser.dv_compression_->DelegatedDataView(ex_policy)),
      compression_rate_(encloser.dv_compression_rate_->DelegatedDataView(ex_policy)),
      vel_(encloser.dv_vel_->DelegatedDataView(ex_policy)),
      dpos_(encloser.dv_dpos_->DelegatedDataView(ex_policy)),
      pos_(encloser.inner_relation_->dvSourcePosition()->DelegatedDataView(ex_policy)),
      Vol_(encloser.dv_Vol_->DelegatedDataView(ex_policy)),
      correction_(ex_policy, encloser.kernel_correction_),
      position_and_volume_(delegatedIfUsed(ex_policy, encloser.dv_position_and_volume_)),
      compact_correction_(delegatedIfUsed(ex_policy, encloser.dv_compact_correction_)) {}
//=================================================================================================//
template <class RiemannSolverType, class KernelCorrectionType, typename... Parameters>
void AcousticStep1stHalf<Inner<OneLevel, RiemannSolverType, KernelCorrectionType, Parameters...>>::
    InitializeKernel::initialize(size_t index_i, Real dt)
{
    compression_[index_i] += 0.5 * dt * compression_rate_[index_i];
    rho_[index_i] = compression_[index_i] * eos_.getReferenceDensity(index_i);
    p_[index_i] = eos_.PressureFromDensity(index_i, rho_[index_i]);
    dpos_[index_i] += vel_[index_i] * dt * 0.5;

    if constexpr (is_neighbor_state_compact_)
    {
        position_and_volume_[index_i] = VectorAndScalar(pos_[index_i], Vol_[index_i]);
        compact_correction_[index_i] = CompactSymmetricMatrix(correction_(index_i));
    }
}
//=================================================================================================//
template <class RiemannSolverType, class KernelCorrectionType, typename... Parameters>
template <class ExecutionPolicy, class EncloserType>
AcousticStep1stHalf<Inner<OneLevel, RiemannSolverType, KernelCorrectionType, Parameters...>>::
    InteractKernel::InteractKernel(const ExecutionPolicy &ex_policy, EncloserType &encloser)
    : BaseInteraction::InteractKernel(ex_policy, encloser),
      correction_(ex_policy, encloser.kernel_correction_),
      riemann_(ex_policy, encloser.riemann_solver_),
      Vol_(encloser.dv_Vol_->DelegatedDataView(ex_policy)),
      p_(encloser.dv_p_->DelegatedDataView(ex_policy)),
      compression_(encloser.dv_compression_->DelegatedDataView(ex_policy)),
      compression_rate_(encloser.dv_compression_rate_->DelegatedDataView(ex_policy)),
      force_(encloser.dv_force_->DelegatedDataView(ex_policy)),
      position_and_volume_(delegatedIfUsed(ex_policy, encloser.dv_position_and_volume_)),
      compact_correction_(delegatedIfUsed(ex_policy, encloser.dv_compact_correction_)) {}
//=================================================================================================//
template <class RiemannSolverType, class KernelCorrectionType, typename... Parameters>
void AcousticStep1stHalf<Inner<OneLevel, RiemannSolverType, KernelCorrectionType, Parameters...>>::
    InteractKernel::interact(size_t index_i, Real dt)
{
    // Sums to be multiplied, respectively, with the pressure and the correction of the particle itself.
    Vecd corrected_gradient_sum = Vecd::Zero();
    Vecd pressure_gradient_sum = Vecd::Zero();
    Real compression_dissipation(0);
    const Real p_i = p_[index_i];
    const auto last_neighbor = this->LastNeighbor(index_i);
    for (auto n = this->FirstNeighbor(index_i); n != last_neighbor; ++n)
    {
        UnsignedInt index_j = this->neighbor_index_[n];
        const Real p_j = p_[index_j];
        Real dW_ijV_j;
        Vecd nablaW_ijV_j, corrected_gradient;
        if constexpr (is_neighbor_state_compact_)
        {
            const VectorAndScalar neighbor = position_and_volume_[index_j];
            const Vecd r_ij = this->src_pos_[index_i] - neighbor.Vector();
            dW_ijV_j = this->dW(r_ij) * neighbor.Scalar();
            nablaW_ijV_j = dW_ijV_j * unitVector(r_ij);
            corrected_gradient = compact_correction_[index_j] * nablaW_ijV_j;
        }
        else
        {
            dW_ijV_j = this->dW_ij(index_i, index_j) * Vol_[index_j];
            nablaW_ijV_j = dW_ijV_j * this->e_ij(index_i, index_j);
            corrected_gradient = correction_(index_j, index_i) * nablaW_ijV_j;
        }

        corrected_gradient_sum += riemann_.WeightP_i(index_i, index_j) * corrected_gradient;
        pressure_gradient_sum += riemann_.WeightP_j(index_i, index_j) * p_j * nablaW_ijV_j;
        compression_dissipation += riemann_.DissipativeUJump(index_i, index_j, p_i - p_j) * dW_ijV_j;
    }
    force_[index_i] -= Real(2) * Vol_[index_i] *
                       (p_i * corrected_gradient_sum + correction_(index_i) * pressure_gradient_sum);
    compression_rate_[index_i] = compression_dissipation * compression_[index_i];
}
//=================================================================================================//
template <class RiemannSolverType, class KernelCorrectionType, typename... Parameters>
template <class ExecutionPolicy, class EncloserType>
AcousticStep1stHalf<Inner<OneLevel, RiemannSolverType, KernelCorrectionType, Parameters...>>::
    UpdateKernel::UpdateKernel(const ExecutionPolicy &ex_policy, EncloserType &encloser)
    : mass_(encloser.dv_mass_->DelegatedDataView(ex_policy)),
      vel_(encloser.dv_vel_->DelegatedDataView(ex_policy)),
      force_(encloser.dv_force_->DelegatedDataView(ex_policy)),
      force_prior_(encloser.dv_force_prior_->DelegatedDataView(ex_policy)) {}
//=================================================================================================//
template <class RiemannSolverType, class KernelCorrectionType, typename... Parameters>
void AcousticStep1stHalf<Inner<OneLevel, RiemannSolverType, KernelCorrectionType, Parameters...>>::
    UpdateKernel::update(size_t index_i, Real dt)
{
    vel_[index_i] += (force_prior_[index_i] + force_[index_i]) / mass_[index_i] * dt;
}
//=================================================================================================//
template <class RiemannSolverType, class KernelCorrectionType, typename... Parameters>
template <class DynamicsIdentifier>
AcousticStep1stHalf<Contact<Wall, RiemannSolverType, KernelCorrectionType, Parameters...>>::
    AcousticStep1stHalf(DynamicsIdentifier &identifier)
    : BaseInteraction(identifier), Interaction<Wall>(identifier),
      kernel_correction_(this->particles_),
      fluid_(DynamicCast<FluidType>(this, this->sph_body_->getMatterMaterial())),
      riemann_solver_(this->fluid_, this->fluid_) {}
//=================================================================================================//
template <class RiemannSolverType, class KernelCorrectionType, typename... Parameters>
template <class ExecutionPolicy, class EncloserType>
AcousticStep1stHalf<Contact<Wall, RiemannSolverType, KernelCorrectionType, Parameters...>>::
    InteractKernel::InteractKernel(const ExecutionPolicy &ex_policy, EncloserType &encloser)
    : BaseInteraction::InteractKernel(ex_policy, encloser),
      correction_(ex_policy, encloser.kernel_correction_),
      riemann_(ex_policy, encloser.riemann_solver_),
      Vol_(encloser.dv_Vol_->DelegatedDataView(ex_policy)),
      rho_(encloser.dv_rho_->DelegatedDataView(ex_policy)),
      mass_(encloser.dv_mass_->DelegatedDataView(ex_policy)),
      p_(encloser.dv_p_->DelegatedDataView(ex_policy)),
      compression_(encloser.dv_compression_->DelegatedDataView(ex_policy)),
      compression_rate_(encloser.dv_compression_rate_->DelegatedDataView(ex_policy)),
      force_(encloser.dv_force_->DelegatedDataView(ex_policy)),
      force_prior_(encloser.dv_force_prior_->DelegatedDataView(ex_policy)),
      contact_Vol_(encloser.dv_contact_Vol_->DelegatedDataView(ex_policy)),
      wall_acc_ave_(encloser.dv_wall_acc_ave_->DelegatedDataView(ex_policy)) {}
//=================================================================================================//
template <class RiemannSolverType, class KernelCorrectionType, typename... Parameters>
void AcousticStep1stHalf<Contact<Wall, RiemannSolverType, KernelCorrectionType, Parameters...>>::
    InteractKernel::interact(size_t index_i, Real dt)
{
    Vecd force_sum = Vecd::Zero();
    Real compression_dissipation(0);
    const Real p_i = p_[index_i];
    const Real rho_i = rho_[index_i];
    const Vecd external_acceleration = force_prior_[index_i] / mass_[index_i];
    const auto last_neighbor = this->LastNeighbor(index_i);
    for (auto n = this->FirstNeighbor(index_i); n != last_neighbor; ++n)
    {
        UnsignedInt index_j = this->neighbor_index_[n];
        const Real dW_ijV_j = this->dW_ij(index_i, index_j) * contact_Vol_[index_j];
        const Vecd e_ij = this->e_ij(index_i, index_j);
        const Real r_ij = this->vec_r_ij(index_i, index_j).dot(e_ij);

        const Real face_wall_external_acceleration =
            (external_acceleration - wall_acc_ave_[index_j]).dot(-e_ij);
        const Real p_j_in_wall = p_i + rho_i * r_ij * SMAX(Real(0), face_wall_external_acceleration);
        force_sum -= (p_i + p_j_in_wall) * dW_ijV_j * e_ij;
        compression_dissipation +=
            riemann_.DissipativeUJump(index_i, index_j, p_i - p_j_in_wall) * dW_ijV_j;
    }
    force_[index_i] += correction_(index_i) * force_sum * Vol_[index_i];
    compression_rate_[index_i] += compression_dissipation * compression_[index_i];
}
//=================================================================================================//
template <class RiemannSolverType, class KernelCorrectionType, typename... Parameters>
template <class DynamicsIdentifier>
AcousticStep1stHalf<Contact<RiemannSolverType, KernelCorrectionType, Parameters...>>::
    AcousticStep1stHalf(DynamicsIdentifier &identifier)
    : BaseInteraction(identifier), kernel_correction_(this->particles_),
      contact_kernel_correction_(this->contact_particles_),
      source_fluid_(DynamicCast<SourceFluidType>(this, this->sph_body_->getMatterMaterial())),
      target_fluid_(DynamicCast<TargetFluidType>(this, this->contact_body_->getMatterMaterial())),
      riemann_solvers_(source_fluid_, target_fluid_),
      dv_contact_p_(this->contact_particles_->template registerStateVariable<Real>("Pressure")) {}
//=================================================================================================//
template <class RiemannSolverType, class KernelCorrectionType, typename... Parameters>
template <class ExecutionPolicy, class EncloserType>
AcousticStep1stHalf<Contact<RiemannSolverType, KernelCorrectionType, Parameters...>>::
    InteractKernel::InteractKernel(
        const ExecutionPolicy &ex_policy, EncloserType &encloser)
    : BaseInteraction::InteractKernel(ex_policy, encloser),
      correction_(ex_policy, encloser.kernel_correction_),
      contact_correction_(ex_policy, encloser.contact_kernel_correction_),
      riemann_(ex_policy, encloser.riemann_solvers_),
      Vol_(encloser.dv_Vol_->DelegatedDataView(ex_policy)),
      p_(encloser.dv_p_->DelegatedDataView(ex_policy)),
      compression_(encloser.dv_compression_->DelegatedDataView(ex_policy)),
      compression_rate_(encloser.dv_compression_rate_->DelegatedDataView(ex_policy)),
      force_(encloser.dv_force_->DelegatedDataView(ex_policy)),
      contact_Vol_(encloser.dv_contact_Vol_->DelegatedDataView(ex_policy)),
      contact_p_(encloser.dv_contact_p_->DelegatedDataView(ex_policy)) {}
//=================================================================================================//
template <class RiemannSolverType, class KernelCorrectionType, typename... Parameters>
void AcousticStep1stHalf<Contact<RiemannSolverType, KernelCorrectionType, Parameters...>>::
    InteractKernel::interact(size_t index_i, Real dt)
{
    Vecd force_sum = Vecd::Zero();
    Real compression_dissipation(0);
    for (auto n = this->FirstNeighbor(index_i); n != this->LastNeighbor(index_i); ++n)
    {
        UnsignedInt index_j = this->neighbor_index_[n];
        Real dW_ijV_j = this->dW_ij(index_i, index_j) * contact_Vol_[index_j];
        Vecd e_ij = this->e_ij(index_i, index_j);

        force_sum -= riemann_.AverageP(
                         index_i, index_j,
                         static_cast<CorrectionDataType>(contact_correction_(index_j) * p_[index_i]),
                         static_cast<CorrectionDataType>(correction_(index_i) * contact_p_[index_j])) *
                     2.0 * dW_ijV_j * e_ij;
        compression_dissipation +=
            riemann_.DissipativeUJump(index_i, index_j, p_[index_i] - contact_p_[index_j]) * dW_ijV_j;
    }
    force_[index_i] += force_sum * Vol_[index_i];
    compression_rate_[index_i] += compression_dissipation * compression_[index_i];
}
//=================================================================================================//
} // namespace fluid_dynamics
} // namespace SPH
#endif // ACOUSTIC_STEP_1ST_HALF_HPP
