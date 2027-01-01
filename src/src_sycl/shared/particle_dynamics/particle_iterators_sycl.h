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
 * @file 	particle_iterators_sycl.h
 * @brief 	This is for the base functions for particle iterator.
 * @author	Chi Zhang and Xiangyu Hu
 */

#ifndef PARTICLE_ITERATORS_SYCL_H
#define PARTICLE_ITERATORS_SYCL_H

#include "implementation_sycl.h"
#include "particle_iterators_ck.h"

namespace SPH
{
/** Note that, the host does not wait for the completion of the launched kernels.
 * The order of execution is guaranteed by the in-order queue,
 * and copying data from the device waits for all kernels launched before. */
template <class UnaryFunc>
void particle_for(const ParallelDevicePolicy &par_device,
                  const IndexRange &particles_range,
                  const UnaryFunc &unary_func)
{
    execution_instance.launch(particles_range.size(), unary_func);
}

template <class Identifier, class UnaryFunc>
void particle_for(const LoopRangeCK<SequencedDevicePolicy, Identifier> &loop_range,
                  const UnaryFunc &unary_func)
{
    const UnsignedInt loop_bound = loop_range.LoopBound();
    sycl::ext::oneapi::experimental::single_task(
        execution_instance.getQueue(),
        [=]()
        {
            for (UnsignedInt i = 0; i != loop_bound; i++)
                loop_range.computeUnit(unary_func, i);
        });
}

template <class Identifier, class UnaryFunc>
void particle_for(const LoopRangeCK<ParallelDevicePolicy, Identifier> &loop_range,
                  const UnaryFunc &unary_func)
{
    execution_instance.launch(loop_range.LoopBound(),
                              [=](size_t i)
                              { loop_range.computeUnit(unary_func, i); });
}

/** Reduction with a single kernel. Each work-item first reduces its own part of the range,
 * then the results are combined within the work-group and finally on the host.
 * As the partition only depends on the loop bound, the result is reproducible. */
template <typename Operation, class Identifier, class ReturnType, class UnaryFunc>
ReturnType particle_reduce(const LoopRangeCK<ParallelDevicePolicy, Identifier> &loop_range,
                           ReturnType temp, const UnaryFunc &unary_func)
{
    constexpr size_t group_size = 128;
    constexpr size_t max_groups = 256;
    const size_t loop_bound = loop_range.LoopBound();
    if (loop_bound == 0)
        return temp;

    const size_t groups = SMIN((loop_bound + group_size - 1) / group_size, max_groups);
    const size_t work_items = groups * group_size;
    auto &sycl_queue = execution_instance.getQueue();
    ReturnType *group_results =
        static_cast<ReturnType *>(execution_instance.getHostBuffer(max_groups * sizeof(ReturnType)));
    sycl_queue.submit(
        [&](sycl::handler &cgh)
        {
            sycl::local_accessor<ReturnType> local_results(group_size, cgh);
            cgh.parallel_for(
                sycl::nd_range<1>(work_items, group_size),
                [=](sycl::nd_item<1> item)
                {
                    Operation operation;
                    ReturnType result = temp;
                    for (size_t i = item.get_global_id(0); i < loop_bound; i += work_items)
                    {
                        result = operation(result, loop_range.computeUnit(temp, operation, unary_func, i));
                    }
                    const size_t local_id = item.get_local_id(0);
                    local_results[local_id] = result;
                    for (size_t stride = group_size / 2; stride != 0; stride /= 2)
                    {
                        item.barrier(sycl::access::fence_space::local_space);
                        if (local_id < stride)
                        {
                            local_results[local_id] =
                                operation(local_results[local_id], local_results[local_id + stride]);
                        }
                    }
                    if (local_id == 0)
                    {
                        group_results[item.get_group(0)] = local_results[0];
                    }
                });
        });
    sycl_queue.wait_and_throw();

    Operation operation;
    ReturnType result = temp;
    for (size_t k = 0; k != groups; ++k)
    {
        result = operation(result, group_results[k]);
    }
    return result;
}
} // namespace SPH
#endif // PARTICLE_ITERATORS_SYCL_H
