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
 * @file 	environment_surface_force.h
 * @brief 	The pressure of a liquid on the surface of rigid and of elastic solids.
 */

#ifndef ENVIRONMENT_SURFACE_FORCE_H
#define ENVIRONMENT_SURFACE_FORCE_H

#include "base_material.h"
#include "environment_control.h"
#include "interaction_ck.hpp"
#include "riemann_solver_ck.hpp"

#include <map>

namespace SPH
{
/** The edges and the faces of the lattice cell of a particle, after the motion of the solid. */
struct SurfaceCell
{
    Vecd edges_[Dimensions];   /**< of a unit cell */
    Vecd normals_[Dimensions]; /**< unit vectors */
    Real areas_[Dimensions];   /**< relative to the initial ones */
};

/** The surface of a body moved by EnvironmentMotionCK. */
class RigidSurface
{
  public:
    template <class MotionType>
    explicit RigidSurface(MotionType &motion)
        : environments_(motion.getEnvironments()), components_(motion.NumberOfComponents()), dv_rotation_(motion.dvRotation()),
          dv_environment_id_(environments_.dvEnvironmentID(motion.getSPHBody().getBaseParticles())),
          dv_component_id_(motion.dvComponentID()) {};
    Environments &getEnvironments() { return environments_; };
    UnsignedInt Component(UnsignedInt index_i) { return dv_component_id_->Data()[index_i]; };

    class ComputingKernel
    {
        UnsignedInt components_;
        Mat3d *rotation_;
        UnsignedInt *environment_id_, *component_id_;

      public:
        template <class ExecutionPolicy>
        ComputingKernel(const ExecutionPolicy &ex_policy, RigidSurface &encloser)
            : components_(encloser.components_), rotation_(encloser.dv_rotation_->DelegatedData(ex_policy)),
              environment_id_(encloser.dv_environment_id_->DelegatedData(ex_policy)),
              component_id_(encloser.dv_component_id_->DelegatedData(ex_policy)) {};

        SurfaceCell operator()(UnsignedInt index_i) const
        {
            const Mat3d rotation = rotation_[environment_id_[index_i] * components_ + component_id_[index_i]];
            SurfaceCell cell;
            for (int d = 0; d != Dimensions; ++d)
            {
                cell.edges_[d] = cell.normals_[d] = degradeToVecd(Vec3d(rotation.col(d)));
                cell.areas_[d] = Real(1);
            }
            return cell;
        };
    };

  protected:
    Environments &environments_;
    UnsignedInt components_;
    DiscreteVariable<Mat3d> *dv_rotation_;
    DiscreteVariable<UnsignedInt> *dv_environment_id_, *dv_component_id_;
};

/** The surface of a body with the variable "DeformationGradient". The area vectors follow from Nanson's formula. */
class DeformedSurface
{
  public:
    DeformedSurface(SPHBody &body, Environments &environments)
        : environments_(environments),
          dv_F_(body.getBaseParticles().template getVariableByName<Matd>("DeformationGradient")) {};
    Environments &getEnvironments() { return environments_; };
    UnsignedInt Component(UnsignedInt index_i) { return 0; };

    class ComputingKernel
    {
        Matd *F_;

      public:
        template <class ExecutionPolicy>
        ComputingKernel(const ExecutionPolicy &ex_policy, DeformedSurface &encloser)
            : F_(encloser.dv_F_->DelegatedData(ex_policy)) {};

        SurfaceCell operator()(UnsignedInt index_i) const
        {
            const Matd F = F_[index_i];
            const Matd cofactors = F.determinant() * F.inverse().transpose();
            SurfaceCell cell;
            for (int d = 0; d != Dimensions; ++d)
            {
                const Vecd area_vector = cofactors.col(d);
                cell.edges_[d] = F.col(d);
                cell.areas_[d] = area_vector.norm();
                cell.normals_[d] = area_vector / (cell.areas_[d] + TinyReal);
            }
            return cell;
        };
    };

  protected:
    Environments &environments_;
    DiscreteVariable<Matd> *dv_F_;
};

/**
 * @class EnvironmentPressureForceCK
 * @brief The force "PressureForceFromFluid" on the particles of a RigidSurface or a DeformedSurface.
 * @details The particles of a solid are initially on a lattice, so that its surface consists of the faces of the lattice cells
 * without a neighboring particle of the same component. The area vectors of these faces move with the solid. They add up
 * to zero, and the volume within them is that of the particles. Hence, there is no force by a constant pressure, and
 * a pressure increasing linearly with the depth gives the buoyancy of this volume, for any arrangement of the particles. With the sum over pairs of
 * FSI::PressureForceFromFluid, the disordered particles near a moving solid cause a resistance, which increases with the pressure.
 * The pressure at a face is extrapolated from the particles in front of it, so that both sides of a thin wall are distinguished.
 * It increases with the depth as in a liquid at rest. Including the acceleration of the solid makes the added mass too large.
 * The dissipative part is the same as in FSI::PressureForceFromFluid. The reaction on the liquid is still that of the pairs.
 * The difference and the area in contact with the liquid are saved for EnvironmentForceBalanceCK, to be executed afterwards.
 * For a deformed surface, the sum of the area vectors has a small error which decreases with the spacing.
 */
template <typename...>
class EnvironmentPressureForceCK;

template <class SurfaceType, typename... Parameters>
class EnvironmentPressureForceCK<Contact<SurfaceType, Parameters...>> : public Interaction<Contact<Parameters...>>
{
    using BaseInteraction = Interaction<Contact<Parameters...>>;
    using RiemannSolverType = AcousticRiemannSolverCK;
    using FluidType = typename RiemannSolverType::SourceFluid;
    using RiemannKernel = typename RiemannSolverType::ComputingKernel;
    using SurfaceKernel = typename SurfaceType::ComputingKernel;
    static constexpr int faces_ = 2 * Dimensions;

  public:
    template <class ContactRelationType>
    EnvironmentPressureForceCK(ContactRelationType &contact_relation, const SurfaceType &surface)
        : BaseInteraction(contact_relation), surface_(surface),
          spacing_(this->sph_body_->getSPHAdaptation().ReferenceSpacing()),
          riemann_solver_(getFluid(), getFluid()),
          dv_is_exposed_(this->particles_->template registerDiscreteVariable<UnsignedInt>("ExposedFaces", this->particles_->ParticlesBound())),
          dv_force_(this->particles_->template registerStateVariable<Vecd>("PressureForceFromFluid", Vecd(Vecd::Zero()))),
          dv_force_difference_(this->particles_->template registerStateVariable<Vecd>("PressureForceDifference", Vecd(Vecd::Zero()))),
          dv_wetted_area_(this->particles_->template registerStateVariable<Real>("WettedArea", Real(0))),
          dv_acc_(getSolid().AverageAccelerationVariable(this->particles_)),
          dv_vel_(getSolid().AverageVelocityVariable(this->particles_)),
          dv_n_(this->particles_->template getVariableByName<Vecd>("NormalDirection")),
          dv_contact_rho_(this->contact_particles_->template getVariableByName<Real>("Density")),
          dv_contact_mass_(this->contact_particles_->template getVariableByName<Real>("Mass")),
          dv_contact_p_(this->contact_particles_->template getVariableByName<Real>("Pressure")),
          dv_contact_vel_(this->contact_particles_->template getVariableByName<Vecd>("Velocity")),
          dv_contact_force_prior_(this->contact_particles_->template getVariableByName<Vecd>("ForcePrior"))
    {
        findFaces();
        reference_weight_ = Real(0.5) * weightOfFlatSurface();
    };
    virtual ~EnvironmentPressureForceCK() {};

    class InteractKernel : public BaseInteraction::InteractKernel
    {
      public:
        template <class ExecutionPolicy, class EncloserType>
        InteractKernel(const ExecutionPolicy &ex_policy, EncloserType &encloser)
            : BaseInteraction::InteractKernel(ex_policy, encloser),
              surface_(ex_policy, encloser.surface_), spacing_(encloser.spacing_),
              reference_weight_(encloser.reference_weight_),
              riemann_(ex_policy, encloser.riemann_solver_),
              is_exposed_(encloser.dv_is_exposed_->DelegatedData(ex_policy)),
              Vol_(encloser.dv_Vol_->DelegatedData(ex_policy)), contact_Vol_(encloser.dv_contact_Vol_->DelegatedData(ex_policy)),
              force_(encloser.dv_force_->DelegatedData(ex_policy)),
              force_difference_(encloser.dv_force_difference_->DelegatedData(ex_policy)),
              wetted_area_(encloser.dv_wetted_area_->DelegatedData(ex_policy)),
              acc_(encloser.dv_acc_->DelegatedData(ex_policy)), vel_(encloser.dv_vel_->DelegatedData(ex_policy)),
              n_(encloser.dv_n_->DelegatedData(ex_policy)),
              contact_rho_(encloser.dv_contact_rho_->DelegatedData(ex_policy)),
              contact_mass_(encloser.dv_contact_mass_->DelegatedData(ex_policy)),
              contact_p_(encloser.dv_contact_p_->DelegatedData(ex_policy)),
              contact_vel_(encloser.dv_contact_vel_->DelegatedData(ex_policy)),
              contact_force_prior_(encloser.dv_contact_force_prior_->DelegatedData(ex_policy)) {};

        void interact(size_t index_i, Real dt = 0.0)
        {
            const Vecd vel_i = vel_[index_i], n_i = n_[index_i];
            const UnsignedInt is_exposed = is_exposed_[index_i];
            const SurfaceCell cell = surface_(index_i);
            Real weight[faces_], mean[faces_], extrapolated[faces_]; // of the pressure
            for (int face = 0; face != faces_; ++face)
                weight[face] = mean[face] = extrapolated[face] = Real(0);

            Vecd dissipation = Vecd::Zero();
            Vecd pair_force = Vecd::Zero(); // the opposite of the force on the liquid, without the dissipation
            for (auto n = this->FirstNeighbor(index_i); n != this->LastNeighbor(index_i); ++n)
            {
                const UnsignedInt index_j = this->neighbor_index_[n];
                const Vecd r_ij = this->vec_r_ij(index_i, index_j);
                const Vecd e_ij = this->e_ij(index_i, index_j);
                const Vecd face_to_fluid_n = -SGN(e_ij.dot(n_i)) * n_i;
                const Real u_jump = Real(2) * (contact_vel_[index_j] - vel_i).dot(face_to_fluid_n);
                const Real dW_ijV_j = this->dW_ij(index_i, index_j) * contact_Vol_[index_j];
                dissipation -= riemann_.DissipativePJump(index_j, index_i, u_jump) * face_to_fluid_n * dW_ijV_j;
                const Vecd external_acceleration = contact_force_prior_[index_j] / contact_mass_[index_j];
                const Real p_j = contact_p_[index_j];
                const Real p_j_in_wall = p_j + contact_rho_[index_j] * r_ij.norm() *
                                                   SMAX(Real(0), (external_acceleration - acc_[index_i]).dot(e_ij));
                pair_force -= (p_j + p_j_in_wall) * dW_ijV_j * e_ij;
                if (is_exposed == 0)
                    continue;

                const Real W_ijV_j = this->W_ij(index_i, index_j) * contact_Vol_[index_j];
                const Vecd p_gradient = contact_rho_[index_j] * external_acceleration;
                for (int d = 0; d != Dimensions; ++d)
                {
                    const Real cosine = -e_ij.dot(cell.normals_[d]);
                    const int face = 2 * d + (cosine > Real(0) ? 1 : 0);
                    if ((is_exposed & (UnsignedInt(1) << face)) == 0)
                        continue;
                    const Real weight_j = W_ijV_j * math::fabs(cosine);
                    const Vecd to_face = r_ij + (cosine > Real(0) ? Real(0.5) : Real(-0.5)) * spacing_ * cell.edges_[d];
                    weight[face] += weight_j;
                    mean[face] += weight_j * p_j;
                    extrapolated[face] += weight_j * (p_j + p_gradient.dot(to_face));
                }
            }

            Vecd force = Vecd::Zero();
            Real wetted_area = 0.0;
            for (int face = 0; face != faces_; ++face)
            {
                if (!(weight[face] > Real(0)))
                    continue;
                const Real area = Vol_[index_i] / spacing_ * cell.areas_[face / 2];
                // the extrapolation does not cause suction, e.g. above the surface of the liquid
                const Real sum = SMAX(extrapolated[face], SMIN(Real(0), mean[face]));
                // the force vanishes smoothly if there are only few particles
                const Real weight_sum = SMAX(weight[face], reference_weight_);
                wetted_area += area * weight[face] / weight_sum;
                force -= (face % 2 == 1 ? area : -area) * sum / weight_sum * cell.normals_[face / 2];
            }
            force_[index_i] = force + dissipation * Vol_[index_i];
            force_difference_[index_i] = pair_force * Vol_[index_i] - force;
            wetted_area_[index_i] = wetted_area;
        };

      protected:
        SurfaceKernel surface_;
        Real spacing_, reference_weight_;
        RiemannKernel riemann_;
        UnsignedInt *is_exposed_;
        Real *Vol_, *contact_Vol_;
        Vecd *force_, *force_difference_;
        Real *wetted_area_;
        Vecd *acc_, *vel_, *n_;
        Real *contact_rho_, *contact_mass_, *contact_p_;
        Vecd *contact_vel_, *contact_force_prior_;
    };

  protected:
    SurfaceType surface_;
    Real spacing_;
    Real reference_weight_ = 0.0; /**< that of half of a flat surface, as at the edge of the liquid */
    RiemannSolverType riemann_solver_;
    DiscreteVariable<UnsignedInt> *dv_is_exposed_; /**< one bit for each face */
    DiscreteVariable<Vecd> *dv_force_, *dv_force_difference_;
    DiscreteVariable<Real> *dv_wetted_area_;
    DiscreteVariable<Vecd> *dv_acc_, *dv_vel_, *dv_n_;
    DiscreteVariable<Real> *dv_contact_rho_, *dv_contact_mass_, *dv_contact_p_;
    DiscreteVariable<Vecd> *dv_contact_vel_, *dv_contact_force_prior_;

    FluidType &getFluid() { return DynamicCast<FluidType>(this, this->contact_body_->getMatterMaterial()); };

    Solid &getSolid() { return DynamicCast<Solid>(this, this->sph_body_->getMatterMaterial()); };

    /** At the initial positions, which are on a lattice. */
    void findFaces()
    {
        const EnvironmentTiling &tiling = surface_.getEnvironments().Tiling();
        UnsignedInt *environment_id = surface_.getEnvironments().dvEnvironmentID(*this->particles_)->Data();
        using Cell = std::array<int, Dimensions + 2>;
        BaseParticles &particles = *this->particles_;
        Vecd *pos = particles.template getVariableByName<Vecd>("InitialPosition")->Data();
        std::map<Cell, UnsignedInt> particle_in_cell;
        StdVec<Cell> cells;
        for (UnsignedInt i = 0; i != particles.TotalRealParticles(); ++i)
        {
            const UnsignedInt environment = environment_id[i];
            const Vecd position = (pos[i] - pos[0] - tiling.Offset(environment) + tiling.Offset(environment_id[0])) / spacing_;
            Cell cell;
            for (int d = 0; d != Dimensions; ++d)
                cell[d] = int(std::lround(position[d]));
            cell[Dimensions] = int(environment);
            cell[Dimensions + 1] = int(surface_.Component(i));
            cells.push_back(cell);
            if (!particle_in_cell.emplace(cell, i).second)
                throw SPHError(__FILE__, __LINE__) << "the particles of '" << this->sph_body_->Name() << "' are not on a lattice";
        }
        for (UnsignedInt i = 0; i != particles.TotalRealParticles(); ++i)
        {
            UnsignedInt is_exposed = 0;
            for (int face = 0; face != faces_; ++face)
            {
                Cell neighbor = cells[i];
                neighbor[face / 2] += face % 2 == 1 ? 1 : -1;
                if (particle_in_cell.find(neighbor) == particle_in_cell.end())
                    is_exposed |= UnsignedInt(1) << face;
            }
            dv_is_exposed_->Data()[i] = is_exposed;
        }
    };

    /** The sum of the weights if the liquid in front of the face is on the same lattice. */
    Real weightOfFlatSurface()
    {
        Kernel &kernel = *this->sph_body_->getSPHAdaptation().getKernel();
        const int range = int(kernel.CutOffRadius() / spacing_) + 1;
        Real sum = 0.0;
        for (int i = 1; i <= range; ++i)
            for (int j = -range; j <= range; ++j)
                for (int k = Dimensions == 3 ? -range : 0; k <= (Dimensions == 3 ? range : 0); ++k)
                {
                    const Vecd displacement = degradeToVecd(Vec3d(Vec3d(i, j, k) * spacing_));
                    const Real distance = displacement.norm();
                    if (distance < kernel.CutOffRadius())
                        sum += kernel.W(distance, displacement) * pow(spacing_, Dimensions) * Real(i) * spacing_ / distance;
                }
        return sum;
    };
};

/**
 * @class EnvironmentForceBalanceCK
 * @brief Makes the total force of EnvironmentPressureForceCK on the given bodies the opposite of that on the liquid in each environment.
 * @details The pressure of a liquid in SPH is that of a column which is higher by a part of the spacing. It does not matter for
 * a solid within the liquid, but for the weight of the liquid in a container. Therefore, the difference of the total
 * forces is distributed over the surface in contact with the liquid, which is mostly that of the container.
 * All bodies in contact with the liquid have to be given. The particles are divided into chunks, so that the result
 * does not depend on the scheduling. They must not be sorted.
 */
template <class ExecutionPolicy>
class EnvironmentForceBalanceCK : public BaseDynamics<void>
{
    static constexpr UnsignedInt chunk_size_ = 128;
    struct Sums
    {
        Vecd force_;
        Real area_;
    };
    struct Body
    {
        UnsignedInt particles_;
        DiscreteVariable<Vecd> *dv_force_, *dv_force_difference_;
        DiscreteVariable<Real> *dv_wetted_area_;
        DiscreteVariable<UnsignedInt> *dv_environment_id_;
        UniquePtr<DiscreteVariable<UnsignedInt>> dv_sorted_, dv_chunk_begin_, dv_first_chunk_;
        UniquePtr<DiscreteVariable<Sums>> dv_chunk_sums_;
    };
    UnsignedInt environments_;
    StdVec<Body> bodies_;
    UniquePtr<DiscreteVariable<Sums>> dv_sums_;
    UniquePtr<DiscreteVariable<Vecd>> dv_pressure_; /**< the force for a unit area */

    static UniquePtr<DiscreteVariable<UnsignedInt>> createIndexes(const std::string &name, const StdVec<UnsignedInt> &values)
    {
        return makeUnique<DiscreteVariable<UnsignedInt>>(name, values.size(), [&](UnsignedInt n)
                                                         { return values[n]; });
    };

  public:
    EnvironmentForceBalanceCK(const StdVec<SPHBody *> &bodies, Environments &environments)
        : BaseDynamics<void>(), environments_(environments.NumberOfEnvironments()),
          dv_sums_(makeUnique<DiscreteVariable<Sums>>("PressureForceSums", environments_)),
          dv_pressure_(makeUnique<DiscreteVariable<Vecd>>("PressureDifference", environments_))
    {
        for (SPHBody *sph_body : bodies)
        {
            BaseParticles &particles = sph_body->getBaseParticles();
            Body body;
            body.particles_ = particles.TotalRealParticles();
            body.dv_force_ = particles.template getVariableByName<Vecd>("PressureForceFromFluid");
            body.dv_force_difference_ = particles.template getVariableByName<Vecd>("PressureForceDifference");
            body.dv_wetted_area_ = particles.template getVariableByName<Real>("WettedArea");
            body.dv_environment_id_ = environments.dvEnvironmentID(particles);
            StdVec<StdVec<UnsignedInt>> particles_of_environments(environments_);
            for (UnsignedInt i = 0; i != body.particles_; ++i)
                particles_of_environments[body.dv_environment_id_->Data()[i]].push_back(i);
            StdVec<UnsignedInt> sorted, chunk_begin{0}, first_chunk{0};
            for (const StdVec<UnsignedInt> &indexes : particles_of_environments)
            {
                for (size_t begin = 0; begin < indexes.size(); begin += chunk_size_)
                {
                    const size_t end = SMIN(begin + chunk_size_, indexes.size());
                    sorted.insert(sorted.end(), indexes.begin() + begin, indexes.begin() + end);
                    chunk_begin.push_back(sorted.size());
                }
                first_chunk.push_back(chunk_begin.size() - 1);
            }
            body.dv_sorted_ = createIndexes("ParticlesOfEnvironments", sorted);
            body.dv_chunk_begin_ = createIndexes("ChunkBegin", chunk_begin);
            body.dv_first_chunk_ = createIndexes("FirstChunk", first_chunk);
            body.dv_chunk_sums_ = makeUnique<DiscreteVariable<Sums>>("ChunkSums", chunk_begin.size() - 1);
            bodies_.push_back(std::move(body));
        }
    };
    virtual ~EnvironmentForceBalanceCK() {};

    virtual void exec(Real dt = 0.0) override
    {
        ExecutionPolicy ex_policy;
        Sums *sums = dv_sums_->DelegatedData(ex_policy);
        bool is_first = true;
        for (Body &body : bodies_)
        {
            Vecd *force_difference = body.dv_force_difference_->DelegatedData(ex_policy);
            Real *wetted_area = body.dv_wetted_area_->DelegatedData(ex_policy);
            UnsignedInt *sorted = body.dv_sorted_->DelegatedData(ex_policy);
            UnsignedInt *chunk_begin = body.dv_chunk_begin_->DelegatedData(ex_policy);
            UnsignedInt *first_chunk = body.dv_first_chunk_->DelegatedData(ex_policy);
            Sums *chunk_sums = body.dv_chunk_sums_->DelegatedData(ex_policy);
            generic_for(ex_policy, IndexRange(0, body.dv_chunk_sums_->getSize()),
                        [=](size_t chunk)
                        {
                            Sums sum{Vecd::Zero(), Real(0)};
                            for (UnsignedInt n = chunk_begin[chunk]; n != chunk_begin[chunk + 1]; ++n)
                            {
                                sum.force_ += force_difference[sorted[n]];
                                sum.area_ += wetted_area[sorted[n]];
                            }
                            chunk_sums[chunk] = sum;
                        });
            generic_for(ex_policy, IndexRange(0, environments_),
                        [=](size_t k)
                        {
                            Sums sum = is_first ? Sums{Vecd::Zero(), Real(0)} : sums[k];
                            for (UnsignedInt chunk = first_chunk[k]; chunk != first_chunk[k + 1]; ++chunk)
                            {
                                sum.force_ += chunk_sums[chunk].force_;
                                sum.area_ += chunk_sums[chunk].area_;
                            }
                            sums[k] = sum;
                        });
            is_first = false;
        }
        Vecd *pressure = dv_pressure_->DelegatedData(ex_policy);
        generic_for(ex_policy, IndexRange(0, environments_),
                    [=](size_t k)
                    {
                        const Sums sum = sums[k];
                        pressure[k] = sum.area_ > Real(0) ? Vecd(sum.force_ / sum.area_) : Vecd(Vecd::Zero());
                    });
        for (Body &body : bodies_)
        {
            Vecd *force = body.dv_force_->DelegatedData(ex_policy);
            Real *wetted_area = body.dv_wetted_area_->DelegatedData(ex_policy);
            UnsignedInt *environment_id = body.dv_environment_id_->DelegatedData(ex_policy);
            generic_for(ex_policy, IndexRange(0, body.particles_),
                        [=](size_t i)
                        { force[i] += wetted_area[i] * pressure[environment_id[i]]; });
        }
    };
};

/**
 * @class EnvironmentAppliedForceCK
 * @brief Adds the final force of EnvironmentPressureForceCK to the "ForcePrior" of an elastic body.
 */
class EnvironmentAppliedForceCK : public LocalDynamics, public ForcePriorCK
{
  public:
    /** To be defined after the computation of the force. */
    explicit EnvironmentAppliedForceCK(SPHBody &sph_body)
        : LocalDynamics(sph_body),
          ForcePriorCK(particles_, particles_->template getVariableByName<Vecd>("PressureForceFromFluid")) {};
    virtual ~EnvironmentAppliedForceCK() {};
    using UpdateKernel = ForcePriorCK::UpdateKernel;
};
} // namespace SPH
#endif // ENVIRONMENT_SURFACE_FORCE_H
