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
 * @details Each particle at the surface of the soft body is a sphere, whose radius is its initial distance from the surface.
 * The pressure depends on the overlap of this sphere with the shape of the rigid component, whose signed distance is saved
 * on a mesh with half of the spacing of the particles, so that the force is continuous also at edges.
 * With a coarser one, particles in concave edges, e.g. between the bottom and the wall of a container, would be pushed away.
 * The stiffness is that of the soft body over one spacing for a small overlap, and increases with it, so that tools do not
 * get through the surface. This is stable with the acoustic time step of the soft body.
 * The friction is that of Coulomb. Without sliding, it is given by a spring, whose elongation is saved for each
 * particle and rotates with the component, so that a gripped body does not creep.
 * A particle can touch two components at the same time, others are ignored.
 * The forces on the components are the opposite ones at the same points, so that the momenta are conserved.
 * They are added to those of the motion, and averaged like those of EnvironmentForceCK.
 * To be executed after the motion of both bodies and, if there is one, after EnvironmentForceCK which is not added.
 * Without such an object, this one has to reset the force of the motion (is_added=false).
 * The particles of the soft body must not be sorted. Their positions are those of EnvironmentDisplacementCK.
 */
template <class ExecutionPolicy>
class EnvironmentSoftContactCK : public BaseDynamics<void>
{
    static constexpr UnsignedInt chunk_size_ = 128;
    static constexpr UnsignedInt slots_ = 2; /**< components for each particle */
    /** The signed distance from a component, which is negative inside, in the frame of the environment at the initial pose. */
    struct DistanceMesh
    {
        Vec3d lower_;
        Real spacing_;
        UnsignedInt size_[3], begin_;

        /** False if the position is not in the mesh, i.e. far away. */
        bool interpolate(const Real *values, const Vec3d &position, Real &distance, Vec3d &gradient) const
        {
            const Vec3d local = (position - lower_) / spacing_;
            UnsignedInt cell[3];
            Real part[3];
            for (int d = 0; d != 3; ++d)
            {
                if (!(local[d] >= Real(0) && local[d] < Real(size_[d] - 1)))
                    return false;
                cell[d] = UnsignedInt(local[d]);
                part[d] = local[d] - Real(cell[d]);
            }
            distance = Real(0);
            gradient = Vec3d::Zero();
            for (UnsignedInt corner = 0; corner != 8; ++corner)
            {
                Real weight[3], slope[3];
                UnsignedInt index[3];
                for (int d = 0; d != 3; ++d)
                {
                    const UnsignedInt bit = (corner >> d) & 1;
                    index[d] = cell[d] + bit;
                    weight[d] = bit == 1 ? part[d] : Real(1) - part[d];
                    slope[d] = bit == 1 ? Real(1) : Real(-1);
                }
                const Real value = values[begin_ + (index[0] * size_[1] + index[1]) * size_[2] + index[2]];
                distance += weight[0] * weight[1] * weight[2] * value;
                gradient += value * Vec3d(slope[0] * weight[1] * weight[2], weight[0] * slope[1] * weight[2],
                                          weight[0] * weight[1] * slope[2]);
            }
            return true;
        };
    };

    EnvironmentMotionCK<ExecutionPolicy> &motion_;
    Environments &environments_;
    BaseParticles &particles_;
    Real spacing_, density_, sound_speed_, friction_;
    bool is_added_;
    UnsignedInt components_, bodies_; /**< in one and in all environments */
    Real averaged_time_ = 0.0;
    DiscreteVariable<Real> *dv_depth_;
    DiscreteVariable<Vecd> *dv_contact_force_, *dv_force_prior_;
    DiscreteVariable<UnsignedInt> *dv_slot_component_[slots_];
    DiscreteVariable<Vecd> *dv_slot_slip_[slots_];
    UniquePtr<DiscreteVariable<Vecd>> dv_slot_force_[slots_];
    UniquePtr<DiscreteVariable<UnsignedInt>> dv_surface_particles_, dv_chunk_begin_, dv_chunk_environment_, dv_first_chunk_;
    UniquePtr<DiscreteVariable<Vec3d>> dv_chunk_force_, dv_chunk_torque_;
    DiscreteVariable<Vec3d> *dv_average_force_, *dv_average_torque_;
    DiscreteVariable<Real> dv_volume_; /**< of the components */
    UniquePtr<DiscreteVariable<DistanceMesh>> dv_meshes_;
    UniquePtr<DiscreteVariable<Real>> dv_distances_;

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

    void createMeshes(const StdVec<Shape *> &shapes)
    {
        StdVec<DistanceMesh> meshes;
        UnsignedInt total = 0;
        for (Shape *shape : shapes)
        {
            BoundingBoxd bounds = shape->getBounds();
            DistanceMesh mesh;
            mesh.spacing_ = Real(0.5) * spacing_;
            mesh.begin_ = total;
            mesh.lower_ = upgradeToVec3d(bounds.lower_) - Vec3d::Constant(Real(1.5) * spacing_);
            const Vec3d size = upgradeToVec3d(bounds.upper_) + Vec3d::Constant(Real(1.5) * spacing_) - mesh.lower_;
            for (int d = 0; d != 3; ++d)
                mesh.size_[d] = UnsignedInt(std::ceil(size[d] / mesh.spacing_ - Real(1.0e-3))) + 1;
            total += mesh.size_[0] * mesh.size_[1] * mesh.size_[2];
            meshes.push_back(mesh);
        }
        dv_meshes_ = makeUnique<DiscreteVariable<DistanceMesh>>("DistanceMeshes", meshes.size(), [&](UnsignedInt n)
                                                                { return meshes[n]; });
        dv_distances_ = makeUnique<DiscreteVariable<Real>>("Distances", total);
        Real *distances = dv_distances_->Data();
        for (size_t c = 0; c != shapes.size(); ++c)
        {
            const DistanceMesh &mesh = meshes[c];
            Shape *shape = shapes[c];
            generic_for(ParallelPolicy{}, IndexRange(0, mesh.size_[0] * mesh.size_[1] * mesh.size_[2]),
                        [&, shape](size_t n)
                        {
                            const Vec3d node(Real(n / mesh.size_[2] / mesh.size_[1]), Real(n / mesh.size_[2] % mesh.size_[1]),
                                             Real(n % mesh.size_[2]));
                            distances[mesh.begin_ + n] = shape->findSignedDistance(degradeToVecd(Vec3d(mesh.lower_ + mesh.spacing_ * node)));
                        });
        }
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
    /** To be defined at the initial state, after the integration of the soft body and after the motion.
     *  The shapes are those of the components in the frame of the environment. */
    EnvironmentSoftContactCK(SPHBody &soft_body, EnvironmentMotionCK<ExecutionPolicy> &motion,
                             const StdVec<Shape *> &shapes, Real friction, bool is_added)
        : BaseDynamics<void>(), motion_(motion), environments_(motion.getEnvironments()),
          particles_(soft_body.getBaseParticles()), spacing_(soft_body.getSPHAdaptation().ReferenceSpacing()),
          density_(DynamicCast<ElasticSolid>(this, soft_body.getMatterMaterial()).ReferenceDensity()),
          sound_speed_(DynamicCast<ElasticSolid>(this, soft_body.getMatterMaterial()).ReferenceSoundSpeed()),
          friction_(friction), is_added_(is_added), components_(motion.NumberOfComponents()),
          bodies_(environments_.NumberOfEnvironments() * components_),
          dv_depth_(registerDepth(soft_body)),
          dv_contact_force_(particles_.template registerStateVariable<Vecd>("ContactForce")),
          dv_force_prior_(particles_.template registerStateVariable<Vecd>("ForcePrior")),
          dv_average_force_(environments_.template registerVariable<Vec3d>(
              motion.getSPHBody().Name() + "SoftAverageForce", Vec3d::Zero(), components_)),
          dv_average_torque_(environments_.template registerVariable<Vec3d>(
              motion.getSPHBody().Name() + "SoftAverageTorque", Vec3d::Zero(), components_)),
          dv_volume_("ComponentVolume", components_)
    {
        if (shapes.size() != components_)
        {
            throw SPHError(__FILE__, __LINE__) << "there are " << shapes.size() << " shapes for " << components_ << " components";
        }
        createMeshes(shapes);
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

        BaseParticles &rigid_particles = motion.getSPHBody().getBaseParticles();
        UnsignedInt *rigid_environment_id = environments_.dvEnvironmentID(rigid_particles)->Data();
        Real *volume = rigid_particles.template getVariableByName<Real>("VolumetricMeasure")->Data();
        std::fill(dv_volume_.Data(), dv_volume_.Data() + components_, Real(0));
        for (UnsignedInt j = 0; j != rigid_particles.TotalRealParticles(); ++j)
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
        dv_chunk_begin_ = createIndexes("SoftChunkBegin", chunk_begin);
        dv_chunk_environment_ = createIndexes("SoftChunkEnvironment", chunk_environment);
        dv_first_chunk_ = createIndexes("SoftFirstChunk", first_chunk);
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
        UnsignedInt *environment_id = environments_.dvEnvironmentID(particles_)->DelegatedData(ex_policy);
        Vecd *local_position = particles_.template getVariableByName<Vecd>("LocalPosition")->DelegatedData(ex_policy);
        Vecd *vel = particles_.template getVariableByName<Vecd>("Velocity")->DelegatedData(ex_policy);
        Real *depth = dv_depth_->DelegatedData(ex_policy);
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
        DistanceMesh *meshes = dv_meshes_->DelegatedData(ex_policy);
        Real *distances = dv_distances_->DelegatedData(ex_policy);
        Vec3d *center = motion_.dvCenter()->DelegatedData(ex_policy);
        Vec3d *translation = motion_.dvTranslation()->DelegatedData(ex_policy);
        Mat3d *rotation = motion_.dvRotation()->DelegatedData(ex_policy);
        Vec3d *velocity = motion_.dvVelocity()->DelegatedData(ex_policy);
        Vec3d *angular_velocity = motion_.dvAngularVelocity()->DelegatedData(ex_policy);
        Real *mass = motion_.dvMass()->DelegatedData(ex_policy);
        Real *volume = dv_volume_.DelegatedData(ex_policy);
        const UnsignedInt components = components_;
        const Real spacing = spacing_, density = density_, sound_speed = sound_speed_, friction = friction_;
        const Real area = math::pow(spacing, Dimensions - 1);
        generic_for(
            ex_policy, IndexRange(0, dv_surface_particles_->getSize()),
            [=](size_t index)
            {
                const UnsignedInt i = surface_particles[index];
                const UnsignedInt k = environment_id[i];
                const Vec3d position = upgradeToVec3d(local_position[i]);
                UnsignedInt component[slots_];
                Vecd slip[slots_], normal_force[slots_], sliding[slots_];
                Real touched_area[slots_];
                for (UnsignedInt s = 0; s != slots_; ++s)
                {
                    component[s] = components;
                    slip[s] = normal_force[s] = sliding[s] = Vecd::Zero();
                    touched_area[s] = Real(0);
                }

                UnsignedInt s = 0;
                for (UnsignedInt c = 0; c != components && s != slots_; ++c)
                {
                    const UnsignedInt m = k * components + c;
                    const Vec3d arm = position - center[c] - translation[m];
                    Real distance;
                    Vec3d gradient;
                    if (!meshes[c].interpolate(distances, center[c] + rotation[m].transpose() * arm, distance, gradient))
                        continue;
                    const Real overlap = depth[i] - distance;
                    const Real slope = gradient.norm();
                    if (!(overlap > Real(0)) || !(slope > TinyReal))
                        continue;

                    component[s] = c;
                    const Vecd normal = degradeToVecd(Vec3d(rotation[m] * gradient / slope));
                    const Real impedance = sound_speed * (mass[m] > Real(0) ? SMIN(density, mass[m] / volume[c]) : density);
                    const Vecd relative = vel[i] - degradeToVecd(Vec3d(velocity[m] + angular_velocity[m].cross(arm)));
                    const Real normal_velocity = relative.dot(normal);
                    const Real pressure = SMAX(
                        Real(0), impedance * (sound_speed * overlap / spacing * (Real(1) + overlap / spacing) - normal_velocity));
                    normal_force[s] = area * pressure * normal;
                    sliding[s] = area * impedance * (relative - normal_velocity * normal);
                    touched_area[s] = area * impedance;
                    ++s;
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
        Vecd *local_position = particles_.template getVariableByName<Vecd>("LocalPosition")->DelegatedData(ex_policy);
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
                                const Vec3d arm = upgradeToVec3d(local_position[i]) - current_center;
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
