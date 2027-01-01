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
 * @file device_writable.h
 * @brief Keeps track of the host accessible quantities which may be modified by device kernels.
 * @details When a computing kernel is constructed, all the single variables it obtains are recorded,
 * and they are marked as modified whenever this kernel is launched.
 * The host copy is then updated when it is accessed next time.
 */

#ifndef DEVICE_WRITABLE_H
#define DEVICE_WRITABLE_H

#include <algorithm>
#include <vector>

namespace SPH
{
namespace execution
{
/** A kernel is obtained first and launched later, and the host value may be required in between,
 * e.g. for the loop bound. Therefore, a synchronization only makes the host value up to date
 * when a kernel has been launched after the last time the variable was marked. */
class DeviceWritable
{
    static inline size_t number_of_launches_ = 0;

  public:
    static void countLaunch() { ++number_of_launches_; };

    void setModifiedOnDevice()
    {
        is_modified_on_device_ = true;
        launches_when_modified_ = number_of_launches_;
    };
    /** The device data is used without a computing kernel, so that the launches are not known. */
    void setAlwaysModifiedOnDevice()
    {
        is_always_modified_ = true;
        is_modified_on_device_ = true;
    };

  protected:
    bool isModifiedOnDevice() const { return is_modified_on_device_; };

    void setSynchronized() const
    {
        is_modified_on_device_ = is_always_modified_ || launches_when_modified_ == number_of_launches_;
    };

    ~DeviceWritable() {}; // not to be deleted by the pointer of this class

  private:
    mutable bool is_modified_on_device_ = false;
    bool is_always_modified_ = false;
    size_t launches_when_modified_ = 0;
};

class DeviceWritableRecord
{
    std::vector<DeviceWritable *> writables_;
    static inline thread_local DeviceWritableRecord *active_ = nullptr;

  public:
    class Scope // records are only taken within a scope
    {
        DeviceWritableRecord *previous_;

      public:
        explicit Scope(DeviceWritableRecord &record) : previous_(active_) { active_ = &record; };
        ~Scope() { active_ = previous_; };
        Scope(const Scope &) = delete;
        Scope &operator=(const Scope &) = delete;
    };

    static void add(DeviceWritable *writable)
    {
        if (active_ == nullptr)
        {
            writable->setAlwaysModifiedOnDevice(); // used outside of a computing kernel
            return;
        }
        auto &writables = active_->writables_;
        if (std::find(writables.begin(), writables.end(), writable) == writables.end())
        {
            writables.push_back(writable);
        }
    };

    void setAllModified()
    {
        for (DeviceWritable *writable : writables_)
        {
            writable->setModifiedOnDevice();
        }
    };
};
} // namespace execution
} // namespace SPH
#endif // DEVICE_WRITABLE_H
