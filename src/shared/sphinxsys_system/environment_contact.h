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
 * @file 	environment_contact.h
 * @brief 	Contact forces between the rigid components of a body in each environment.
 * @author	Chi Zhang and Xiangyu Hu
 */

#ifndef ENVIRONMENT_CONTACT_H
#define ENVIRONMENT_CONTACT_H

#include "environment_control.h"

#include "cell_linked_list.hpp"

namespace SPH
{
/**
 * @class EnvironmentContactCK
 * @brief Elastic contact with damping and friction of free components with each other and with the other ones.
 * @details Each particle at the surface represents a piece of it, at its initial distance from the surface.
 * The force of a pair depends on the overlap of these pieces along the average normal direction. It is the opposite
 * for the other particle, so that the momentum is conserved. The stiffness is that of the liquid, given by its
 * density and sound speed, and lower for light components, so that the acoustic time step is stable.
 * The friction is that of Coulomb but viscous for small velocities, so that there is a slow creep instead of sticking.
 * The result is the variable "ContactForce" of the particles, to be added up by EnvironmentForceCK.
 * To be executed after the motion, and defined after the masses are given. The lists of particles which may come into
 * contact are updated by updateConfiguration(), together with the other relations after the cell linked list.
 * A list is long enough for two layers of particles at the surface. Particles exceeding it are ignored.
 */
template <class ExecutionPolicy>
class EnvironmentContactCK : public BaseDynamics<void>
{
    static constexpr UnsignedInt list_size_ = 48;
    using NeighborSearch = typename CellLinkedList<SPHAdaptation>::NeighborSearch;

    EnvironmentMotionCK<ExecutionPolicy> &motion_;
    Environments &environments_;
    BaseParticles &particles_;
    CellLinkedList<SPHAdaptation> &cell_linked_list_;
    Implementation<ExecutionPolicy, CellLinkedList<SPHAdaptation>, NeighborSearch> neighbor_search_;
    Real spacing_, density_, sound_speed_, friction_;
    DiscreteVariable<Real> *dv_depth_; /**< below the surface */
    DiscreteVariable<Vecd> *dv_contact_force_;
    UniquePtr<DiscreteVariable<UnsignedInt>> dv_surface_particles_, dv_list_, dv_list_end_;
    DiscreteVariable<Real> dv_radius_, dv_volume_; /**< of the components */

  public:
    EnvironmentContactCK(EnvironmentMotionCK<ExecutionPolicy> &motion, Real density, Real sound_speed, Real friction)
        : BaseDynamics<void>(), motion_(motion), environments_(motion.getEnvironments()),
          particles_(motion.getSPHBody().getBaseParticles()),
          cell_linked_list_(DynamicCast<CellLinkedList<SPHAdaptation>>(
              this, DynamicCast<RealBody>(this, motion.getSPHBody()).getCellLinkedList())),
          neighbor_search_(cell_linked_list_),
          spacing_(motion.getSPHBody().getSPHAdaptation().ReferenceSpacing()),
          density_(density), sound_speed_(sound_speed), friction_(friction),
          dv_depth_(particles_.template registerDiscreteVariable<Real>("SurfaceDepth", particles_.ParticlesBound())),
          dv_contact_force_(particles_.template registerStateVariable<Vecd>("ContactForce")),
          dv_radius_("ComponentRadius", motion.NumberOfComponents()),
          dv_volume_("ComponentVolume", motion.NumberOfComponents())
    {
        particles_.template addEvolvingVariable<Real>("SurfaceDepth");
        Vecd *pos0 = particles_.template getVariableByName<Vecd>("InitialPosition")->Data();
        Real *volume = particles_.template getVariableByName<Real>("VolumetricMeasure")->Data();
        UnsignedInt *environment_id = environments_.dvEnvironmentID(particles_)->Data();
        UnsignedInt *component_id = motion.dvComponentID()->Data();
        std::fill(dv_radius_.Data(), dv_radius_.Data() + motion.NumberOfComponents(), Real(0));
        std::fill(dv_volume_.Data(), dv_volume_.Data() + motion.NumberOfComponents(), Real(0));
        StdVec<UnsignedInt> surface_particles;
        Shape &shape = motion.getSPHBody().getInitialShape();
        for (UnsignedInt i = 0; i != particles_.TotalRealParticles(); ++i)
        {
            dv_depth_->Data()[i] = (pos0[i] - shape.findClosestPoint(pos0[i])).norm();
            if (dv_depth_->Data()[i] < spacing_)
                surface_particles.push_back(i);
            if (environment_id[i] == 0)
            {
                UnsignedInt c = component_id[i];
                Vec3d position = upgradeToVec3d(Vecd(pos0[i] - environments_.Tiling().Offset(0)));
                dv_radius_.Data()[c] = SMAX(dv_radius_.Data()[c], (position - motion.dvCenter()->Data()[c]).norm());
                dv_volume_.Data()[c] += volume[i];
            }
        }
        if (surface_particles.empty())
        {
            throw SPHError(__FILE__, __LINE__) << "there is no particle at the surface of '" << motion.getSPHBody().Name() << "'";
        }
        dv_surface_particles_ = makeUnique<DiscreteVariable<UnsignedInt>>(
            "SurfaceParticles", surface_particles.size(), [&](UnsignedInt n)
            { return surface_particles[n]; });
        dv_list_ = makeUnique<DiscreteVariable<UnsignedInt>>("ContactList", surface_particles.size() * list_size_);
        dv_list_end_ = makeUnique<DiscreteVariable<UnsignedInt>>("ContactListEnd", surface_particles.size(), [](UnsignedInt)
                                                                 { return UnsignedInt(0); });
    };
    virtual ~EnvironmentContactCK() {};

    void updateConfiguration()
    {
        ExecutionPolicy ex_policy;
        NeighborSearch *neighbor_search = neighbor_search_.getComputingKernel();
        UnsignedInt *surface_particles = dv_surface_particles_->DelegatedData(ex_policy);
        UnsignedInt *list = dv_list_->DelegatedData(ex_policy);
        UnsignedInt *list_end = dv_list_end_->DelegatedData(ex_policy);
        UnsignedInt *environment_id = environments_.dvEnvironmentID(particles_)->DelegatedData(ex_policy);
        UnsignedInt *component_id = motion_.dvComponentID()->DelegatedData(ex_policy);
        Vecd *pos = particles_.template getVariableByName<Vecd>("Position")->DelegatedData(ex_policy);
        Real *depth = dv_depth_->DelegatedData(ex_policy);
        Vecd *origin = environments_.dvOrigin()->DelegatedData(ex_policy);
        Vec3d *center = motion_.dvCenter()->DelegatedData(ex_policy);
        Vec3d *translation = motion_.dvTranslation()->DelegatedData(ex_policy);
        Real *mass = motion_.dvMass()->DelegatedData(ex_policy);
        Real *radius = dv_radius_.DelegatedData(ex_policy);
        UnsignedInt *is_excluded = motion_.dvIsContactExcluded()->DelegatedData(ex_policy);
        const UnsignedInt components = motion_.NumberOfComponents();
        const Real spacing = spacing_;
        // the largest distance of particles in contact is 2.24 spacings, the remainder is for the motion during an advection step
        const Real search_radius = SMIN(Real(2.6) * spacing_, cell_linked_list_.getMesh().GridSpacing());
        generic_for(
            ex_policy, IndexRange(0, dv_surface_particles_->getSize()),
            [=](size_t index)
            {
                const UnsignedInt i = surface_particles[index];
                const UnsignedInt k = environment_id[i];
                const UnsignedInt m_i = k * components + component_id[i];
                const UnsignedInt begin = UnsignedInt(index) * list_size_;
                UnsignedInt end = begin;

                const Vec3d position = upgradeToVec3d(Vecd(pos[i] - origin[k]));
                bool is_near = false;
                for (UnsignedInt c = 0; c != components; ++c)
                {
                    const UnsignedInt m = k * components + c;
                    if (m == m_i || !(mass[m] > Real(0) || mass[m_i] > Real(0)) ||
                        is_excluded[component_id[i] * components + c] != 0)
                        continue;
                    const Real limit = radius[c] + search_radius;
                    is_near = is_near || (position - center[c] - translation[m]).squaredNorm() < limit * limit;
                }
                if (is_near)
                {
                    auto &&search = localKernel(ExecutionPolicy{}, neighbor_search);
                    search.forInnerSearch(
                        pos[i],
                        [&](UnsignedInt j)
                        {
                            if (!((pos[i] - pos[j]).squaredNorm() < search_radius * search_radius) ||
                                !(depth[j] < spacing) || environment_id[j] != k)
                                return;
                            const UnsignedInt m_j = k * components + component_id[j];
                            if (m_j != m_i && (mass[m_i] > Real(0) || mass[m_j] > Real(0)) &&
                                is_excluded[component_id[i] * components + component_id[j]] == 0 && end != begin + list_size_)
                                list[end++] = j;
                        },
                        Vecd::Constant(search_radius));
                }
                list_end[index] = end;
            });
    };

    virtual void exec(Real dt = 0.0) override
    {
        ExecutionPolicy ex_policy;
        UnsignedInt *surface_particles = dv_surface_particles_->DelegatedData(ex_policy);
        UnsignedInt *list = dv_list_->DelegatedData(ex_policy);
        UnsignedInt *list_end = dv_list_end_->DelegatedData(ex_policy);
        UnsignedInt *environment_id = environments_.dvEnvironmentID(particles_)->DelegatedData(ex_policy);
        UnsignedInt *component_id = motion_.dvComponentID()->DelegatedData(ex_policy);
        Vecd *pos = particles_.template getVariableByName<Vecd>("Position")->DelegatedData(ex_policy);
        Vecd *vel = particles_.template getVariableByName<Vecd>("Velocity")->DelegatedData(ex_policy);
        Vecd *n = particles_.template getVariableByName<Vecd>("NormalDirection")->DelegatedData(ex_policy);
        Real *depth = dv_depth_->DelegatedData(ex_policy);
        Vecd *contact_force = dv_contact_force_->DelegatedData(ex_policy);
        Real *mass = motion_.dvMass()->DelegatedData(ex_policy);
        Real *volume = dv_volume_.DelegatedData(ex_policy);
        const UnsignedInt components = motion_.NumberOfComponents();
        const Real spacing = spacing_, density = density_, sound_speed = sound_speed_, friction = friction_;
        const Real tangential_radius = Real(2) * spacing;
        // the sum over a layer of particles gives the area of one of them
        const Real area = math::pow(spacing, Dimensions - 1);
        const Real weight = Dimensions == 3 ? area * area * Real(3) / (Real(Pi) * tangential_radius * tangential_radius)
                                            : area * area * Real(15) / (Real(16) * tangential_radius);
        generic_for(
            ex_policy, IndexRange(0, dv_surface_particles_->getSize()),
            [=](size_t index)
            {
                const UnsignedInt i = surface_particles[index];
                const UnsignedInt k = environment_id[i];
                const UnsignedInt m_i = k * components + component_id[i];
                const UnsignedInt begin = UnsignedInt(index) * list_size_;
                const UnsignedInt end = list_end[index];
                if (begin >= end)
                {
                    contact_force[i] = Vecd::Zero();
                    return;
                }

                auto effective_density = [&](UnsignedInt m) -> Real
                { return mass[m] > Real(0) ? SMIN(density, mass[m] / volume[m - k * components]) : density; };
                const Real density_i = effective_density(m_i);
                Vecd total_force = Vecd::Zero();
                for (UnsignedInt l = begin; l != end; ++l)
                {
                    const UnsignedInt j = list[l];
                    if (!(n[i].dot(n[j]) < Real(-0.5)))
                        continue;
                    const Vecd normal = (n[j] - n[i]).normalized(); // from j to i
                    const Vecd displacement = pos[i] - pos[j];
                    const Real distance = displacement.dot(normal);
                    const Real overlap = depth[i] + depth[j] - distance;
                    const Real q_square = (displacement - distance * normal).squaredNorm() /
                                          (tangential_radius * tangential_radius);
                    if (!(overlap > Real(0)) || overlap > Real(3) * spacing || q_square >= Real(1))
                        continue;
                    const Real impedance = SMIN(density_i, effective_density(k * components + component_id[j])) * sound_speed;
                    const Vecd velocity = vel[i] - vel[j];
                    const Real normal_velocity = velocity.dot(normal);
                    const Real pressure = SMAX(
                        Real(0), impedance * (Real(0.5) * sound_speed * overlap / spacing - normal_velocity));
                    const Vecd tangential_velocity = velocity - normal_velocity * normal;
                    const Real speed = tangential_velocity.norm();
                    const Real drag = speed > Real(0) ? SMIN(friction * pressure / speed, impedance) : Real(0);
                    total_force += weight * (Real(1) - q_square) * (Real(1) - q_square) *
                                   (pressure * normal - drag * tangential_velocity);
                }
                contact_force[i] = total_force;
            });
    };
};
} // namespace SPH
#endif // ENVIRONMENT_CONTACT_H
