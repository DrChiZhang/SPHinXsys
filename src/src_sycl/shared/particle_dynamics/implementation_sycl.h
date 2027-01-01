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
 * @file 	implementation_sycl.h
 * @brief 	Here we define the execution policy relevant to parallel computing.
 * @details This analog of the standard library on the same functions.
 * @author	Alberto Guarnieri and Xiangyu Hu
 */

#ifndef IMPLEMENTATION_SYCL_H
#define IMPLEMENTATION_SYCL_H

#include "device_copyable_variable.h"
#include "execution_policy.h"
#include "implementation.h"
#include "ownership.h"
#include <cstring>
#include <sycl/ext/oneapi/experimental/enqueue_functions.hpp>
#include <sycl/sycl.hpp>

namespace SPH
{
namespace execution
{
class ExecutionInstance
{
  public:
    ExecutionInstance(ExecutionInstance const &) = delete;
    void operator=(ExecutionInstance const &) = delete;

    static ExecutionInstance &getInstance()
    {
        static ExecutionInstance instance;
        return instance;
    }

    sycl::queue &getQueue()
    {
        if (!sycl_queue_)
        {
            // The kernels are executed in the order of launching, so that the host
            // only waits when it needs data from the device.
            sycl_queue_ = makeUnique<sycl::queue>(
                sycl::default_selector_v, sycl::property_list{sycl::property::queue::in_order()});
            auto device = sycl_queue_->get_device();
            unsigned long max_workgroup_size = device.get_info<sycl::info::device::max_work_group_size>();
            work_group_size_ = SMIN(max_workgroup_size, 128UL);
        }
        return *sycl_queue_;
    }

    auto getWorkGroupSize() const
    {
        return work_group_size_;
    }

    void setWorkGroupSize(size_t work_group_size)
    {
        work_group_size_ = work_group_size;
    }

    static inline sycl::nd_range<1> getUniformNdRange(size_t global_size, size_t local_size)
    {
        return {global_size % local_size ? (global_size / local_size + 1) * local_size : global_size, local_size};
    }

    inline sycl::nd_range<1> getUniformNdRange(size_t global_size) const
    {
        // sycl::nd_range is trivially-copyable, no std::move required
        return getUniformNdRange(global_size, work_group_size_);
    }

    /** Launch a kernel on a one-dimensional range without waiting for its completion. */
    template <class UnaryFunc>
    void launch(size_t loop_bound, const UnaryFunc &unary_func)
    {
        if (loop_bound == 0)
            return;
        DeviceWritable::countLaunch();
        sycl::ext::oneapi::experimental::nd_launch(
            getQueue(), getUniformNdRange(loop_bound),
            [=](sycl::nd_item<1> index)
            {
                if (index.get_global_id(0) < loop_bound)
                    unary_func(index.get_global_id(0));
            });
    }

    /** Host memory which can be written by device kernels, kept for reuse. */
    void *getHostBuffer(size_t bytes)
    {
        if (host_buffer_size_ < bytes)
        {
            if (host_buffer_ != nullptr)
            {
                getQueue().wait_and_throw();
                sycl::free(host_buffer_, getQueue());
            }
            host_buffer_ = sycl::malloc_host(bytes, getQueue());
            host_buffer_size_ = bytes;
        }
        return host_buffer_;
    }

  private:
    ExecutionInstance() : work_group_size_(128), sycl_queue_() {}

    size_t work_group_size_;
    UniquePtr<sycl::queue> sycl_queue_;
    void *host_buffer_ = nullptr; // not freed at exit, when the device context may already be closed
    size_t host_buffer_size_ = 0;

} static &execution_instance = ExecutionInstance::getInstance();

} // namespace execution

/* SYCL memory transfer utilities */
template <class T>
inline T *allocateDeviceOnly(std::size_t size)
{
    return sycl::malloc_device<T>(size, execution::execution_instance.getQueue());
}

template <class T>
inline T *allocateDeviceShared(std::size_t size)
{
    return sycl::malloc_shared<T>(size, execution::execution_instance.getQueue());
}

/** Set a value on the device without waiting. Kernels launched before still use the old one. */
template <class T>
inline void setDeviceValue(const T &value, T *device)
{
    struct Bytes // not all data types are declared as device copyable
    {
        alignas(T) unsigned char data[sizeof(T)];
    } bytes;
    std::memcpy(&bytes, &value, sizeof(T));
    sycl::ext::oneapi::experimental::single_task(
        execution::execution_instance.getQueue(),
        [=]()
        { *reinterpret_cast<Bytes *>(device) = bytes; });
}

template <class T>
inline T *allocateHostStaging(std::size_t size)
{
    return sycl::malloc_host<T>(size, execution::execution_instance.getQueue());
}

template <class T>
inline void freeDeviceData(T *device_mem)
{
    auto &queue = execution::execution_instance.getQueue();
    queue.wait_and_throw(); // the memory may still be in use by a launched kernel
    sycl::free(device_mem, queue);
}

template <class T>
inline void copyToDevice(const T *host, T *device, std::size_t size)
{
    execution::execution_instance.getQueue().memcpy(device, host, size * sizeof(T)).wait_and_throw();
}

template <class T>
inline void copyToDevice(const T &value, T *device, std::size_t size)
{
    execution::execution_instance.getQueue().fill(device, value, size).wait_and_throw();
}

template <class T>
inline void copyFromDevice(T *host, const T *device, std::size_t size)
{
    execution::execution_instance.getQueue().memcpy(host, device, size * sizeof(T)).wait_and_throw();
}

namespace execution
{
template <class ComputingKernelType>
inline ComputingKernelType *allocateComputingKernelOnDevice()
{
    return allocateDeviceOnly<ComputingKernelType>(1);
}

template <class ComputingKernelType>
inline void copyComputingKernelToDevice(ComputingKernelType *host_kernel,
                                        ComputingKernelType *device_kernel)
{
    copyToDevice(host_kernel, device_kernel, 1);
}

template <class ComputingKernelType>
inline void freeComputingKernelOnDevice(ComputingKernelType *device_kernel)
{
    freeDeviceData(device_kernel);
}
} // namespace execution
} // namespace SPH
#endif // IMPLEMENTATION_SYCL_H
