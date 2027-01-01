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
 * @file 	environment_reduce.h
 * @brief 	Reduced quantities, e.g. energies and forces, of each environment.
 * @author	Chi Zhang and Xiangyu Hu
 */

#ifndef ENVIRONMENT_REDUCE_H
#define ENVIRONMENT_REDUCE_H

#include "algorithm_primitive.h"
#include "base_local_dynamics.h"
#include "environments.h"

namespace SPH
{
/**
 * @class EnvironmentReduceCK
 * @brief Any reduce method for a body is evaluated for each environment.
 * @details The particles are divided into blocks. Each block is reduced into one value for each environment.
 * Then, the blocks are combined, first in groups on the device and finally on the host.
 */
template <class ExecutionPolicy, class ReduceType>
class EnvironmentReduceCK : public ReduceType
{
    static_assert(std::is_same_v<typename ReduceType::RangeIdentifier, SPHBody>,
                  "\n Error: only for methods reducing all particles of a body!\n");
    using ReduceKernel = typename ReduceType::ReduceKernel;
    using ReturnType = typename ReduceType::ReturnType;
    using Operation = typename ReduceType::OperationType;
    using FinishDynamics = typename ReduceType::FinishDynamics;

    static constexpr UnsignedInt block_size_ = 128;
    static constexpr UnsignedInt max_blocks_ = 4096;
    static constexpr UnsignedInt groups_ = 32;

    Environments &environments_;
    DiscreteVariable<UnsignedInt> *dv_environment_id_;
    Implementation<ExecutionPolicy, ReduceType, ReduceKernel> kernel_implementation_;
    FinishDynamics finish_dynamics_;
    UnsignedInt number_of_environments_, particles_bound_;
    DiscreteVariable<ReturnType> dv_blocks_, dv_groups_;

    static UnsignedInt Blocks(UnsignedInt particles)
    {
        return SMIN(particles / block_size_ + 1, max_blocks_);
    };

  public:
    using OutputType = typename FinishDynamics::OutputType;

    /** The arguments after the body are those of the reduce method. */
    template <typename... Args>
    EnvironmentReduceCK(Environments &environments, SPHBody &sph_body, Args &&...args)
        : ReduceType(sph_body, std::forward<Args>(args)...), environments_(environments),
          dv_environment_id_(environments.dvEnvironmentID(sph_body.getBaseParticles())),
          kernel_implementation_(*this), finish_dynamics_(*this),
          number_of_environments_(environments.NumberOfEnvironments()),
          particles_bound_(sph_body.getBaseParticles().ParticlesBound()),
          dv_blocks_("EnvironmentBlocks", number_of_environments_ * Blocks(particles_bound_), this->reference_),
          dv_groups_("EnvironmentGroups", number_of_environments_ * groups_, this->reference_){};
    virtual ~EnvironmentReduceCK() {};

    /** One value for each environment. */
    StdVec<OutputType> exec(Real dt = 0.0)
    {
        ExecutionPolicy ex_policy;
        this->setupDynamics(dt);
        ReduceKernel *reduce_kernel = kernel_implementation_.getComputingKernel();
        UnsignedInt *environment_id = dv_environment_id_->DelegatedData(ex_policy);
        ReturnType *block_values = dv_blocks_.DelegatedData(ex_policy);
        ReturnType *group_values = dv_groups_.DelegatedData(ex_policy);
        const ReturnType reference = this->reference_;
        const UnsignedInt environments = number_of_environments_;
        const UnsignedInt particles = this->particles_->TotalRealParticles();
        const UnsignedInt blocks = Blocks(particles);
        const UnsignedInt block_size = particles / blocks + 1;
        constexpr UnsignedInt groups = groups_;

        generic_for(ex_policy, IndexRange(0, blocks),
                    [=](size_t block)
                    {
                        auto &&kernel = localKernel(ExecutionPolicy{}, reduce_kernel);
                        Operation operation;
                        ReturnType *values = block_values + block * environments;
                        for (UnsignedInt k = 0; k != environments; ++k)
                            values[k] = reference;
                        UnsignedInt end = SMIN(UnsignedInt(block + 1) * block_size, particles);
                        for (UnsignedInt i = UnsignedInt(block) * block_size; i < end; ++i)
                        {
                            ReturnType &value = values[environment_id[i]];
                            value = operation(value, kernel.reduce(i, dt));
                        }
                    });

        generic_for(ex_policy, IndexRange(0, environments * groups),
                    [=](size_t index)
                    {
                        Operation operation;
                        UnsignedInt environment = UnsignedInt(index) % environments;
                        ReturnType value = reference;
                        for (UnsignedInt block = UnsignedInt(index) / environments; block < blocks; block += groups)
                            value = operation(value, block_values[block * environments + environment]);
                        group_values[index] = value;
                    });

        dv_groups_.prepareForOutput(ex_policy);
        StdVec<OutputType> results;
        for (UnsignedInt k = 0; k != environments; ++k)
        {
            ReturnType value = reference;
            for (UnsignedInt group = 0; group != groups; ++group)
                value = this->operation_(value, dv_groups_.Data()[group * environments + k]);
            results.push_back(finish_dynamics_.Result(value));
        }
        return results;
    };
};
} // namespace SPH
#endif // ENVIRONMENT_REDUCE_H
