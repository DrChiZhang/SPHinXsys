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
 * @file 	environment_force.h
 * @brief 	Total force and torque on the rigid components of a body in each environment.
 * @author	Chi Zhang and Xiangyu Hu
 */

#ifndef ENVIRONMENT_FORCE_H
#define ENVIRONMENT_FORCE_H

#include "environment_control.h"

#include <array>

namespace SPH
{
/**
 * @class EnvironmentForceCK
 * @brief Add up given forces of the particles, e.g. "PressureForceFromFluid", for each component and environment.
 * @details The results are the variables "Force" and "Torque" of the motion, and their averages over a period,
 * all in the frame of the environment. Another object with is_added=true adds its forces to those of the motion,
 * but has its own averages. These are distinguished by the name. The particles of the body must not be sorted.
 * The particles of each component are divided into chunks, so that the result does not depend on the scheduling.
 */
template <class ExecutionPolicy>
class EnvironmentForceCK : public BaseDynamics<void>
{
    static constexpr UnsignedInt chunk_size_ = 128;
    static constexpr UnsignedInt max_forces_ = 4;
    using VectorVariable = DiscreteVariable<Vec3d>;

    EnvironmentMotionCK<ExecutionPolicy> &motion_;
    Environments &environments_;
    UnsignedInt bodies_; /**< in all environments */
    StdVec<DiscreteVariable<Vecd> *> dv_particle_forces_;
    DiscreteVariable<Vecd> *dv_pos_;
    VectorVariable *dv_average_force_, *dv_average_torque_;
    UniquePtr<DiscreteVariable<UnsignedInt>> dv_particles_, dv_chunk_begin_, dv_chunk_body_, dv_first_chunk_;
    UniquePtr<VectorVariable> dv_chunk_force_, dv_chunk_torque_;
    bool is_added_;
    Real averaged_time_ = 0.0;

    static UniquePtr<DiscreteVariable<UnsignedInt>> createIndexes(const std::string &name, const StdVec<UnsignedInt> &values)
    {
        return makeUnique<DiscreteVariable<UnsignedInt>>(name, values.size(), [&](UnsignedInt n)
                                                         { return values[n]; });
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
    /** To be defined after the methods computing the forces. */
    EnvironmentForceCK(EnvironmentMotionCK<ExecutionPolicy> &motion, const StdVec<std::string> &force_names,
                       const std::string &name = "", bool is_added = false)
        : BaseDynamics<void>(), motion_(motion), environments_(motion.getEnvironments()),
          bodies_(environments_.NumberOfEnvironments() * motion.NumberOfComponents()), is_added_(is_added)
    {
        SPHBody &body = motion.getSPHBody();
        BaseParticles &particles = body.getBaseParticles();
        if (force_names.size() > max_forces_)
        {
            throw SPHError(__FILE__, __LINE__) << "not more than " << max_forces_ << " forces can be added up";
        }
        for (const std::string &name : force_names)
            dv_particle_forces_.push_back(particles.template getVariableByName<Vecd>(name));
        dv_pos_ = particles.template getVariableByName<Vecd>("Position");
        dv_average_force_ = environments_.template registerVariable<Vec3d>(
            body.Name() + name + "AverageForce", Vec3d::Zero(), motion.NumberOfComponents());
        dv_average_torque_ = environments_.template registerVariable<Vec3d>(
            body.Name() + name + "AverageTorque", Vec3d::Zero(), motion.NumberOfComponents());

        UnsignedInt *environment_id = environments_.dvEnvironmentID(particles)->Data();
        UnsignedInt *component_id = motion.dvComponentID()->Data();
        StdVec<StdVec<UnsignedInt>> particles_of_bodies(bodies_);
        for (UnsignedInt i = 0; i != particles.TotalRealParticles(); ++i)
            particles_of_bodies[environment_id[i] * motion.NumberOfComponents() + component_id[i]].push_back(i);

        StdVec<UnsignedInt> sorted, chunk_begin{0}, chunk_body, first_chunk{0};
        for (UnsignedInt m = 0; m != bodies_; ++m)
        {
            const StdVec<UnsignedInt> &indexes = particles_of_bodies[m];
            for (size_t begin = 0; begin < indexes.size(); begin += chunk_size_)
            {
                size_t end = SMIN(begin + chunk_size_, indexes.size());
                sorted.insert(sorted.end(), indexes.begin() + begin, indexes.begin() + end);
                chunk_begin.push_back(sorted.size());
                chunk_body.push_back(m);
            }
            first_chunk.push_back(chunk_body.size());
        }
        dv_particles_ = createIndexes("ParticlesOfComponents", sorted);
        dv_chunk_begin_ = createIndexes("ChunkBegin", chunk_begin);
        dv_chunk_body_ = createIndexes("ChunkBody", chunk_body);
        dv_first_chunk_ = createIndexes("FirstChunk", first_chunk);
        dv_chunk_force_ = makeUnique<VectorVariable>("ChunkForce", chunk_body.size());
        dv_chunk_torque_ = makeUnique<VectorVariable>("ChunkTorque", chunk_body.size());
    };
    virtual ~EnvironmentForceCK() {};

    DiscreteVariable<Vec3d> *dvAverageForce() { return dv_average_force_; };
    DiscreteVariable<Vec3d> *dvAverageTorque() { return dv_average_torque_; };

    /** Start a new period. */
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

    /** The time step is the weight for the averages. */
    virtual void exec(Real dt = 0.0) override
    {
        ExecutionPolicy ex_policy;
        averaged_time_ += dt;
        std::array<Vecd *, max_forces_> particle_forces{};
        const UnsignedInt number_of_forces = dv_particle_forces_.size();
        for (UnsignedInt n = 0; n != number_of_forces; ++n)
            particle_forces[n] = dv_particle_forces_[n]->DelegatedData(ex_policy);
        Vecd *pos = dv_pos_->DelegatedData(ex_policy);
        Vecd *origin = environments_.dvOrigin()->DelegatedData(ex_policy);
        Vec3d *center = motion_.dvCenter()->DelegatedData(ex_policy);
        Vec3d *translation = motion_.dvTranslation()->DelegatedData(ex_policy);
        UnsignedInt *particles = dv_particles_->DelegatedData(ex_policy);
        UnsignedInt *chunk_begin = dv_chunk_begin_->DelegatedData(ex_policy);
        UnsignedInt *chunk_body = dv_chunk_body_->DelegatedData(ex_policy);
        UnsignedInt *first_chunk = dv_first_chunk_->DelegatedData(ex_policy);
        Vec3d *chunk_force = dv_chunk_force_->DelegatedData(ex_policy);
        Vec3d *chunk_torque = dv_chunk_torque_->DelegatedData(ex_policy);
        const UnsignedInt components = motion_.NumberOfComponents();
        generic_for(ex_policy, IndexRange(0, dv_chunk_body_->getSize()),
                    [=](size_t chunk)
                    {
                        const UnsignedInt m = chunk_body[chunk];
                        const UnsignedInt k = m / components;
                        const Vec3d current_center = center[m - k * components] + translation[m];
                        Vec3d total_force = Vec3d::Zero();
                        Vec3d total_torque = Vec3d::Zero();
                        for (UnsignedInt n = chunk_begin[chunk]; n != chunk_begin[chunk + 1]; ++n)
                        {
                            const UnsignedInt i = particles[n];
                            Vecd particle_force = Vecd::Zero();
                            for (UnsignedInt l = 0; l != number_of_forces; ++l)
                                particle_force += particle_forces[l][i];
                            const Vec3d force_i = upgradeToVec3d(particle_force);
                            const Vec3d arm = upgradeToVec3d(Vecd(pos[i] - origin[k])) - current_center;
                            total_force += force_i;
                            total_torque += arm.cross(force_i);
                        }
                        chunk_force[chunk] = total_force;
                        chunk_torque[chunk] = total_torque;
                    });

        Vec3d *force = motion_.dvForce()->DelegatedData(ex_policy);
        Vec3d *torque = motion_.dvTorque()->DelegatedData(ex_policy);
        const bool is_added = is_added_;
        Vec3d *average_force = dv_average_force_->DelegatedData(ex_policy);
        Vec3d *average_torque = dv_average_torque_->DelegatedData(ex_policy);
        generic_for(ex_policy, IndexRange(0, bodies_),
                    [=](size_t m)
                    {
                        Vec3d total_force = Vec3d::Zero();
                        Vec3d total_torque = Vec3d::Zero();
                        for (UnsignedInt chunk = first_chunk[m]; chunk != first_chunk[m + 1]; ++chunk)
                        {
                            total_force += chunk_force[chunk];
                            total_torque += chunk_torque[chunk];
                        }
                        force[m] = is_added ? Vec3d(force[m] + total_force) : total_force;
                        torque[m] = is_added ? Vec3d(torque[m] + total_torque) : total_torque;
                        average_force[m] += total_force * dt;
                        average_torque[m] += total_torque * dt;
                    });
    };
};
} // namespace SPH
#endif // ENVIRONMENT_FORCE_H
