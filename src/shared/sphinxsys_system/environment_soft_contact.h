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
 * @file 	environment_soft_contact.h
 * @brief 	Contact of an elastic soft body with the rigid components of another body in many environments.
 */

#ifndef ENVIRONMENT_SOFT_CONTACT_H
#define ENVIRONMENT_SOFT_CONTACT_H

#include "elastic_solid.h"
#include "environment_control.h"

namespace SPH
{
/**
 * @class EnvironmentSoftContactCK
 * @brief Elastic contact with damping and static friction, e.g. for tools which press or grip a soft body.
 * @details Each particle at the surface represents a piece of it, at its initial distance from the surface.
 * The pressure depends on the overlap of these pieces along the normal direction of the rigid component.
 * Its stiffness is that of the soft body over half a spacing, which is stable with the acoustic time step of the soft body.
 * The friction is that of Coulomb. Without sliding, it is given by a spring, whose elongation is saved for each
 * particle and rotates with the component, so that a gripped body does not creep.
 * A particle only has contact in the directions in which it is at the surface of the initial shape, so that an edge of a
 * tool does not push the side of the body. A particle can touch two components at the same time,
 * others are ignored.
 * The forces on the components are the opposite ones at the same points, so that the momenta are conserved.
 * They are added to those of the motion, and averaged like those of EnvironmentForceCK.
 * To be executed after the motion of both bodies and, if there is one, after EnvironmentForceCK which is not added.
 * Without such an object, this one has to reset the force of the motion (is_added=false).
 * The particles of both bodies must not be sorted. The lists of particles which may come into contact are updated by
 * updateConfiguration(), after the cell linked list of the rigid body.
 */
template <class ExecutionPolicy>
class EnvironmentSoftContactCK : public BaseDynamics<void>
{
    static constexpr UnsignedInt list_size_ = 48;
    static constexpr UnsignedInt chunk_size_ = 128;
    static constexpr UnsignedInt slots_ = 2; /**< components for each particle */
    using NeighborSearch = typename CellLinkedList<SPHAdaptation>::NeighborSearch;

    EnvironmentMotionCK<ExecutionPolicy> &motion_;
    Environments &environments_;
    BaseParticles &particles_, &rigid_particles_;
    CellLinkedList<SPHAdaptation> &cell_linked_list_;
    Implementation<ExecutionPolicy, CellLinkedList<SPHAdaptation>, NeighborSearch> neighbor_search_;
    Real spacing_, density_, sound_speed_, friction_;
    bool is_added_;
    UnsignedInt components_, bodies_; /**< in one and in all environments */
    Real averaged_time_ = 0.0;
    DiscreteVariable<Real> *dv_depth_, *dv_rigid_depth_;
    DiscreteVariable<Vecd> *dv_contact_force_, *dv_force_prior_;
    DiscreteVariable<UnsignedInt> *dv_slot_component_[slots_];
    DiscreteVariable<Vecd> *dv_slot_slip_[slots_];
    UniquePtr<DiscreteVariable<Vecd>> dv_slot_force_[slots_];
    UniquePtr<DiscreteVariable<UnsignedInt>> dv_surface_particles_, dv_exposed_, dv_list_, dv_list_end_, dv_chunk_begin_, dv_chunk_environment_, dv_first_chunk_;
    UniquePtr<DiscreteVariable<Vec3d>> dv_chunk_force_, dv_chunk_torque_;
    DiscreteVariable<Vec3d> *dv_average_force_, *dv_average_torque_;
    DiscreteVariable<Real> dv_volume_; /**< of the components */

    static UniquePtr<DiscreteVariable<UnsignedInt>> createIndexes(const std::string &name, const StdVec<UnsignedInt> &values)
    {
        return makeUnique<DiscreteVariable<UnsignedInt>>(name, values.size(), [&](UnsignedInt n)
                                                         { return values[n]; });
    };

    /** Distance from the initial surface. */
    static DiscreteVariable<Real> *registerDepth(SPHBody &body)
    {
        BaseParticles &particles = body.getBaseParticles();
        auto *dv_depth = particles.template registerDiscreteVariable<Real>("SurfaceDepth", particles.ParticlesBound());
        particles.template addEvolvingVariable<Real>("SurfaceDepth");
        Vecd *pos0 = particles.template getVariableByName<Vecd>("InitialPosition")->Data();
        for (UnsignedInt i = 0; i != particles.TotalRealParticles(); ++i)
            dv_depth->Data()[i] = (pos0[i] - body.getInitialShape().findClosestPoint(pos0[i])).norm();
        return dv_depth;
    };

    /** One of the directions to the 26 neighbors on a lattice, which is next to the given one. */
    static UnsignedInt DirectionIndex(const Vec3d &direction)
    {
        const Real limit = Real(0.414) * direction.cwiseAbs().maxCoeff();
        UnsignedInt index = 0, factor = 1;
        for (int d = 0; d != 3; ++d)
        {
            index += factor * (direction[d] > limit ? 2 : direction[d] < -limit ? 0 : 1);
            factor *= 3;
        }
        return index;
    };

    /** One bit for each direction in which there is the surface within one spacing. */
    UnsignedInt findExposedDirections(Shape &shape, const Vecd &position) const
    {
        UnsignedInt exposed = 0;
        for (int x = -1; x != 2; ++x)
            for (int y = -1; y != 2; ++y)
                for (int z = -1; z != 2; ++z)
                {
                    const Vec3d direction(x, y, z);
                    if (x == 0 && y == 0 && z == 0)
                        continue;
                    if (!shape.checkContain(position + spacing_ * degradeToVecd(Vec3d(direction.normalized()))))
                        exposed |= UnsignedInt(1) << DirectionIndex(direction);
                }
        return exposed;
    };

    void scaleAverage(Real factor)
    {
        Vec3d *average_force = dv_average_force_->DelegatedData(ExecutionPolicy{});
        Vec3d *average_torque = dv_average_torque_->DelegatedData(ExecutionPolicy{});
        generic_for(ExecutionPolicy{}, IndexRange(0, bodies_),
                    [=](size_t m)
                    {
                        average_force[m] = factor == Real(0) ? Vec3d(Vec3d::Zero()) : Vec3d(average_force[m] * factor);
                        average_torque[m] = factor == Real(0) ? Vec3d(Vec3d::Zero()) : Vec3d(average_torque[m] * factor);
                    });
    };

  public:
    /** To be defined at the initial state, after the integration of the soft body and after the motion. */
    EnvironmentSoftContactCK(SPHBody &soft_body, EnvironmentMotionCK<ExecutionPolicy> &motion, Real friction, bool is_added)
        : BaseDynamics<void>(), motion_(motion), environments_(motion.getEnvironments()),
          particles_(soft_body.getBaseParticles()), rigid_particles_(motion.getSPHBody().getBaseParticles()),
          cell_linked_list_(DynamicCast<CellLinkedList<SPHAdaptation>>(
              this, DynamicCast<RealBody>(this, motion.getSPHBody()).getCellLinkedList())),
          neighbor_search_(cell_linked_list_), spacing_(soft_body.getSPHAdaptation().ReferenceSpacing()),
          density_(DynamicCast<ElasticSolid>(this, soft_body.getMatterMaterial()).ReferenceDensity()),
          sound_speed_(DynamicCast<ElasticSolid>(this, soft_body.getMatterMaterial()).ReferenceSoundSpeed()),
          friction_(friction), is_added_(is_added), components_(motion.NumberOfComponents()),
          bodies_(environments_.NumberOfEnvironments() * components_),
          dv_depth_(registerDepth(soft_body)), dv_rigid_depth_(registerDepth(motion.getSPHBody())),
          dv_contact_force_(particles_.template registerStateVariable<Vecd>("ContactForce")),
          dv_force_prior_(particles_.template registerStateVariable<Vecd>("ForcePrior")),
          dv_average_force_(environments_.template registerVariable<Vec3d>(
              motion.getSPHBody().Name() + "SoftAverageForce", Vec3d::Zero(), components_)),
          dv_average_torque_(environments_.template registerVariable<Vec3d>(
              motion.getSPHBody().Name() + "SoftAverageTorque", Vec3d::Zero(), components_)),
          dv_volume_("ComponentVolume", components_)
    {
        for (UnsignedInt s = 0; s != slots_; ++s)
        {
            const std::string number = std::to_string(s);
            dv_slot_component_[s] = particles_.template registerDiscreteVariable<UnsignedInt>(
                "TouchedComponent" + number, particles_.ParticlesBound());
            std::fill(dv_slot_component_[s]->Data(), dv_slot_component_[s]->Data() + particles_.ParticlesBound(), components_);
            particles_.template addEvolvingVariable<UnsignedInt>("TouchedComponent" + number);
            dv_slot_slip_[s] = particles_.template registerStateVariable<Vecd>("ContactSlip" + number);
            dv_slot_force_[s] = makeUnique<DiscreteVariable<Vecd>>("SlotForce" + number, particles_.ParticlesBound());
        }

        UnsignedInt *rigid_environment_id = environments_.dvEnvironmentID(rigid_particles_)->Data();
        Real *volume = rigid_particles_.template getVariableByName<Real>("VolumetricMeasure")->Data();
        std::fill(dv_volume_.Data(), dv_volume_.Data() + components_, Real(0));
        for (UnsignedInt j = 0; j != rigid_particles_.TotalRealParticles(); ++j)
        {
            if (rigid_environment_id[j] == 0)
                dv_volume_.Data()[motion.dvComponentID()->Data()[j]] += volume[j];
        }

        UnsignedInt *environment_id = environments_.dvEnvironmentID(particles_)->Data();
        StdVec<StdVec<UnsignedInt>> surfaces(environments_.NumberOfEnvironments());
        for (UnsignedInt i = 0; i != particles_.TotalRealParticles(); ++i)
        {
            if (dv_depth_->Data()[i] < spacing_)
                surfaces[environment_id[i]].push_back(i);
        }
        StdVec<UnsignedInt> sorted, chunk_begin{0}, chunk_environment, first_chunk{0};
        for (UnsignedInt k = 0; k != surfaces.size(); ++k)
        {
            for (size_t begin = 0; begin < surfaces[k].size(); begin += chunk_size_)
            {
                size_t end = SMIN(begin + chunk_size_, surfaces[k].size());
                sorted.insert(sorted.end(), surfaces[k].begin() + begin, surfaces[k].begin() + end);
                chunk_begin.push_back(sorted.size());
                chunk_environment.push_back(k);
            }
            first_chunk.push_back(chunk_environment.size());
        }
        if (sorted.empty())
        {
            throw SPHError(__FILE__, __LINE__) << "there is no particle at the surface of '" << soft_body.Name() << "'";
        }
        dv_surface_particles_ = createIndexes("SoftSurfaceParticles", sorted);
        Vecd *pos0 = particles_.template getVariableByName<Vecd>("InitialPosition")->Data();
        StdVec<UnsignedInt> exposed;
        for (UnsignedInt i : sorted)
            exposed.push_back(findExposedDirections(soft_body.getInitialShape(), pos0[i]));
        dv_exposed_ = createIndexes("SoftExposedDirections", exposed);
        dv_chunk_begin_ = createIndexes("SoftChunkBegin", chunk_begin);
        dv_chunk_environment_ = createIndexes("SoftChunkEnvironment", chunk_environment);
        dv_first_chunk_ = createIndexes("SoftFirstChunk", first_chunk);
        dv_list_ = makeUnique<DiscreteVariable<UnsignedInt>>("SoftContactList", sorted.size() * list_size_);
        dv_list_end_ = makeUnique<DiscreteVariable<UnsignedInt>>("SoftContactListEnd", sorted.size(), [](UnsignedInt)
                                                                 { return UnsignedInt(0); });
        dv_chunk_force_ = makeUnique<DiscreteVariable<Vec3d>>("SoftChunkForce", chunk_environment.size() * components_);
        dv_chunk_torque_ = makeUnique<DiscreteVariable<Vec3d>>("SoftChunkTorque", chunk_environment.size() * components_);
    };
    virtual ~EnvironmentSoftContactCK() {};

    void startAverage()
    {
        averaged_time_ = 0.0;
        scaleAverage(0.0);
    };
    /** The averages are only valid after the end of the period. */
    void finishAverage()
    {
        if (averaged_time_ > 0.0)
            scaleAverage(Real(1) / averaged_time_);
        averaged_time_ = 0.0;
    };

    /** The largest relative motion until the next update of the lists. */
    Real Margin() const { return Real(0.3) * spacing_; };

    void updateConfiguration()
    {
        ExecutionPolicy ex_policy;
        NeighborSearch *neighbor_search = neighbor_search_.getComputingKernel();
        UnsignedInt *surface_particles = dv_surface_particles_->DelegatedData(ex_policy);
        UnsignedInt *list = dv_list_->DelegatedData(ex_policy);
        UnsignedInt *list_end = dv_list_end_->DelegatedData(ex_policy);
        UnsignedInt *environment_id = environments_.dvEnvironmentID(particles_)->DelegatedData(ex_policy);
        UnsignedInt *rigid_environment_id = environments_.dvEnvironmentID(rigid_particles_)->DelegatedData(ex_policy);
        Vecd *pos = particles_.template getVariableByName<Vecd>("Position")->DelegatedData(ex_policy);
        Vecd *rigid_pos = rigid_particles_.template getVariableByName<Vecd>("Position")->DelegatedData(ex_policy);
        Real *rigid_depth = dv_rigid_depth_->DelegatedData(ex_policy);
        const Real spacing = spacing_;
        // the largest distance of particles in contact is 2.24 spacings
        const Real search_radius = SMIN(Real(2.24) * spacing_ + Margin(), cell_linked_list_.getMesh().GridSpacing());
        generic_for(
            ex_policy, IndexRange(0, dv_surface_particles_->getSize()),
            [=](size_t index)
            {
                const UnsignedInt i = surface_particles[index];
                const UnsignedInt begin = UnsignedInt(index) * list_size_;
                UnsignedInt end = begin;
                auto &&search = localKernel(ExecutionPolicy{}, neighbor_search);
                search.forInnerSearch(
                    pos[i],
                    [&](UnsignedInt j)
                    {
                        if ((pos[i] - rigid_pos[j]).squaredNorm() < search_radius * search_radius &&
                            rigid_depth[j] < spacing && rigid_environment_id[j] == environment_id[i] && end != begin + list_size_)
                            list[end++] = j;
                    },
                    Vecd::Constant(search_radius));
                list_end[index] = end;
            });
    };

    virtual void exec(Real dt = 0.0) override
    {
        computeForces(dt);
        addForcesOnComponents(dt);
    };

  protected:
    void computeForces(Real dt)
    {
        ExecutionPolicy ex_policy;
        UnsignedInt *surface_particles = dv_surface_particles_->DelegatedData(ex_policy);
        UnsignedInt *list = dv_list_->DelegatedData(ex_policy);
        UnsignedInt *list_end = dv_list_end_->DelegatedData(ex_policy);
        UnsignedInt *environment_id = environments_.dvEnvironmentID(particles_)->DelegatedData(ex_policy);
        UnsignedInt *component_id = motion_.dvComponentID()->DelegatedData(ex_policy);
        Vecd *pos = particles_.template getVariableByName<Vecd>("Position")->DelegatedData(ex_policy);
        Vecd *vel = particles_.template getVariableByName<Vecd>("Velocity")->DelegatedData(ex_policy);
        UnsignedInt *exposed = dv_exposed_->DelegatedData(ex_policy);
        Matd *F = particles_.template getVariableByName<Matd>("DeformationGradient")->DelegatedData(ex_policy);
        Real *depth = dv_depth_->DelegatedData(ex_policy);
        Vecd *rigid_pos = rigid_particles_.template getVariableByName<Vecd>("Position")->DelegatedData(ex_policy);
        Vecd *rigid_vel = rigid_particles_.template getVariableByName<Vecd>("Velocity")->DelegatedData(ex_policy);
        Vecd *rigid_n = rigid_particles_.template getVariableByName<Vecd>("NormalDirection")->DelegatedData(ex_policy);
        Real *rigid_depth = dv_rigid_depth_->DelegatedData(ex_policy);
        Vecd *contact_force = dv_contact_force_->DelegatedData(ex_policy);
        Vecd *force_prior = dv_force_prior_->DelegatedData(ex_policy);
        UnsignedInt *slot_component[slots_];
        Vecd *slot_slip[slots_], *slot_force[slots_];
        for (UnsignedInt s = 0; s != slots_; ++s)
        {
            slot_component[s] = dv_slot_component_[s]->DelegatedData(ex_policy);
            slot_slip[s] = dv_slot_slip_[s]->DelegatedData(ex_policy);
            slot_force[s] = dv_slot_force_[s]->DelegatedData(ex_policy);
        }
        Mat3d *rotation = motion_.dvRotation()->DelegatedData(ex_policy);
        Real *mass = motion_.dvMass()->DelegatedData(ex_policy);
        Real *volume = dv_volume_.DelegatedData(ex_policy);
        const UnsignedInt components = components_;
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
                const UnsignedInt begin = UnsignedInt(index) * list_size_;
                const UnsignedInt end = list_end[index];
                UnsignedInt component[slots_];
                Vecd slip[slots_], normal_force[slots_], sliding[slots_];
                Real touched_area[slots_];
                for (UnsignedInt s = 0; s != slots_; ++s)
                {
                    component[s] = components;
                    slip[s] = normal_force[s] = sliding[s] = Vecd::Zero();
                    touched_area[s] = Real(0);
                }

                if (begin < end)
                {
                    const UnsignedInt k = environment_id[i];
                    const Matd F_transpose = F[i].transpose();
                    for (UnsignedInt l = begin; l != end; ++l)
                    {
                        const UnsignedInt j = list[l];
                        const Vecd normal = rigid_n[j];
                        const Vecd displacement = pos[i] - rigid_pos[j];
                        const Real distance = displacement.dot(normal);
                        const Real overlap = depth[i] + rigid_depth[j] - distance;
                        const Real q_square = (displacement - distance * normal).squaredNorm() /
                                              (tangential_radius * tangential_radius);
                        if (!(overlap > Real(0)) || overlap > Real(3) * spacing || q_square >= Real(1))
                            continue;
                        // the direction to the component in the initial configuration
                        const Vec3d initial_direction = upgradeToVec3d(Vecd(-F_transpose * normal));
                        if (((exposed[index] >> DirectionIndex(initial_direction)) & UnsignedInt(1)) == 0)
                            continue;

                        const UnsignedInt c = component_id[j];
                        UnsignedInt s = 0;
                        while (s != slots_ && component[s] != c && component[s] != components)
                            ++s;
                        if (s == slots_)
                            continue;
                        component[s] = c;

                        const Real component_mass = mass[k * components + c];
                        const Real impedance = sound_speed * (component_mass > Real(0) ? SMIN(density, component_mass / volume[c]) : density);
                        const Vecd velocity = vel[i] - rigid_vel[j];
                        const Real normal_velocity = velocity.dot(normal);
                        const Real pair_area = weight * (Real(1) - q_square) * (Real(1) - q_square);
                        const Real pressure = SMAX(
                            Real(0), impedance * (Real(0.5) * sound_speed * overlap / spacing - normal_velocity));
                        normal_force[s] += pair_area * pressure * normal;
                        sliding[s] += pair_area * impedance * (velocity - normal_velocity * normal);
                        touched_area[s] += pair_area * impedance;
                    }
                }

                Vecd total_force = Vecd::Zero();
                Vecd force[slots_];
                for (UnsignedInt s = 0; s != slots_; ++s)
                {
                    force[s] = Vecd::Zero();
                    const Real magnitude = normal_force[s].norm();
                    if (component[s] == components || !(magnitude > Real(0)))
                        continue;
                    const Vecd direction = normal_force[s] / magnitude;
                    const Mat3d turn = rotation[environment_id[i] * components + component[s]];
                    for (UnsignedInt old = 0; old != slots_; ++old)
                    {
                        if (slot_component[old][i] == component[s])
                            slip[s] = degradeToVecd(Vec3d(turn * upgradeToVec3d(slot_slip[old][i])));
                    }
                    const Real stiffness = Real(0.5) * sound_speed / spacing * touched_area[s];
                    slip[s] += sliding[s] / touched_area[s] * dt;
                    slip[s] -= slip[s].dot(direction) * direction;
                    Vecd drag = stiffness * slip[s] + sliding[s];
                    drag -= drag.dot(direction) * direction;
                    const Real limit = friction * magnitude;
                    const Real drag_norm = drag.norm();
                    if (drag_norm > limit)
                    {
                        drag *= limit / drag_norm;
                        slip[s] = drag / stiffness; // the remainder is sliding
                    }
                    force[s] = normal_force[s] - drag;
                    total_force += force[s];
                }
                for (UnsignedInt s = 0; s != slots_; ++s)
                {
                    const bool is_touched = force[s].squaredNorm() > Real(0);
                    slot_component[s][i] = is_touched ? component[s] : components;
                    slot_force[s][i] = force[s];
                    slot_slip[s][i] = Vecd::Zero();
                    if (is_touched)
                    {
                        slot_slip[s][i] = degradeToVecd(Vec3d(
                            rotation[environment_id[i] * components + component[s]].transpose() * upgradeToVec3d(slip[s])));
                    }
                }
                force_prior[i] += total_force - contact_force[i];
                contact_force[i] = total_force;
            });
    };

    void addForcesOnComponents(Real dt)
    {
        ExecutionPolicy ex_policy;
        averaged_time_ += dt;
        UnsignedInt *surface_particles = dv_surface_particles_->DelegatedData(ex_policy);
        UnsignedInt *chunk_begin = dv_chunk_begin_->DelegatedData(ex_policy);
        UnsignedInt *chunk_environment = dv_chunk_environment_->DelegatedData(ex_policy);
        UnsignedInt *first_chunk = dv_first_chunk_->DelegatedData(ex_policy);
        Vec3d *chunk_force = dv_chunk_force_->DelegatedData(ex_policy);
        Vec3d *chunk_torque = dv_chunk_torque_->DelegatedData(ex_policy);
        Vecd *pos = particles_.template getVariableByName<Vecd>("Position")->DelegatedData(ex_policy);
        Vecd *origin = environments_.dvOrigin()->DelegatedData(ex_policy);
        Vec3d *center = motion_.dvCenter()->DelegatedData(ex_policy);
        Vec3d *translation = motion_.dvTranslation()->DelegatedData(ex_policy);
        UnsignedInt *slot_component[slots_];
        Vecd *slot_force[slots_];
        for (UnsignedInt s = 0; s != slots_; ++s)
        {
            slot_component[s] = dv_slot_component_[s]->DelegatedData(ex_policy);
            slot_force[s] = dv_slot_force_[s]->DelegatedData(ex_policy);
        }
        const UnsignedInt components = components_;
        generic_for(ex_policy, IndexRange(0, dv_chunk_environment_->getSize() * components),
                    [=](size_t index)
                    {
                        const UnsignedInt chunk = UnsignedInt(index) / components;
                        const UnsignedInt c = UnsignedInt(index) - chunk * components;
                        const UnsignedInt k = chunk_environment[chunk];
                        const Vec3d current_center = center[c] + translation[k * components + c];
                        Vec3d total_force = Vec3d::Zero();
                        Vec3d total_torque = Vec3d::Zero();
                        for (UnsignedInt n = chunk_begin[chunk]; n != chunk_begin[chunk + 1]; ++n)
                        {
                            const UnsignedInt i = surface_particles[n];
                            for (UnsignedInt s = 0; s != slots_; ++s)
                            {
                                if (slot_component[s][i] != c)
                                    continue;
                                const Vec3d force_i = upgradeToVec3d(slot_force[s][i]);
                                const Vec3d arm = upgradeToVec3d(Vecd(pos[i] - origin[k])) - current_center;
                                total_force -= force_i;
                                total_torque -= arm.cross(force_i);
                            }
                        }
                        chunk_force[index] = total_force;
                        chunk_torque[index] = total_torque;
                    });

        Vec3d *force = motion_.dvForce()->DelegatedData(ex_policy);
        Vec3d *torque = motion_.dvTorque()->DelegatedData(ex_policy);
        Vec3d *average_force = dv_average_force_->DelegatedData(ex_policy);
        Vec3d *average_torque = dv_average_torque_->DelegatedData(ex_policy);
        const bool is_added = is_added_;
        generic_for(ex_policy, IndexRange(0, bodies_),
                    [=](size_t m)
                    {
                        const UnsignedInt k = UnsignedInt(m) / components;
                        const UnsignedInt c = UnsignedInt(m) - k * components;
                        Vec3d total_force = Vec3d::Zero();
                        Vec3d total_torque = Vec3d::Zero();
                        for (UnsignedInt chunk = first_chunk[k]; chunk != first_chunk[k + 1]; ++chunk)
                        {
                            total_force += chunk_force[chunk * components + c];
                            total_torque += chunk_torque[chunk * components + c];
                        }
                        force[m] = is_added ? Vec3d(force[m] + total_force) : total_force;
                        torque[m] = is_added ? Vec3d(torque[m] + total_torque) : total_torque;
                        average_force[m] += total_force * dt;
                        average_torque[m] += total_torque * dt;
                    });
    };
};
} // namespace SPH
#endif // ENVIRONMENT_SOFT_CONTACT_H
