#ifndef SPHINXSYS_VARIABLE_SYCL_HPP
#define SPHINXSYS_VARIABLE_SYCL_HPP

#include "implementation_sycl.h"
#include "sphinxsys_variable.h"

namespace SPH
{
//=================================================================================================//
template <typename DataType>
DeviceOnlySingleVariable<DataType>::DeviceOnlySingleVariable(const std::string &name, const DataType &value)
    : Quantity(name), device_only_data_(allocateDeviceOnly<DataType>(1))
{
    copyToDevice(&value, device_only_data_, 1);
}
//=================================================================================================//
template <typename DataType>
DeviceOnlySingleVariable<DataType>::~DeviceOnlySingleVariable()
{
    freeDeviceData(device_only_data_);
}
//=================================================================================================//
template <typename DataType>
void DeviceOnlySingleVariable<DataType>::setValue(const DataType &value)
{
    setDeviceValue(value, device_only_data_);
}
//=================================================================================================//
template <typename DataType>
void DeviceOnlySingleVariable<DataType>::getValue(DataType &value)
{
    copyFromDevice(&value, device_only_data_, 1);
}
//=================================================================================================//
template <typename DataType>
void DiscreteVariable<DataType>::synchronizeWithDevice()
{
    if (isDataDelegated())
    {
        copyFromDevice(data_, device_only_variable_->DeviceOnlyDataField(), getTotalSize());
    }
}
//=================================================================================================//
template <typename DataType>
void DiscreteVariable<DataType>::synchronizeToDevice()
{
    if (isDataDelegated())
    {
        copyToDevice(data_, device_only_variable_->DeviceOnlyDataField(), getTotalSize());
    }
}
//=================================================================================================//
template <typename DataType>
DeviceOnlyDiscreteVariable<DataType>::
    DeviceOnlyDiscreteVariable(DiscreteVariable<DataType> *host_variable)
    : Quantity(host_variable->Name()), device_only_data_(nullptr)
{
    UnsignedInt total_size = host_variable->getTotalSize();
    device_only_data_ = allocateDeviceOnly<DataType>(total_size);
    copyToDevice(host_variable->Data(), device_only_data_, total_size);
}
//=================================================================================================//
template <typename DataType>
DeviceOnlyDiscreteVariable<DataType>::~DeviceOnlyDiscreteVariable()
{
    freeDeviceData(device_only_data_);
}
//=================================================================================================//
template <typename DataType>
void DeviceOnlyDiscreteVariable<DataType>::
    reallocateData(DiscreteVariable<DataType> *host_variable)
{
    freeDeviceData(device_only_data_);
    UnsignedInt new_host_variable_size = host_variable->getTotalSize();
    device_only_data_ = allocateDeviceOnly<DataType>(new_host_variable_size);
}
//=================================================================================================//
template <typename DataType>
DataType *DiscreteVariable<DataType>::DelegatedOnDevice()
{
    if (!isDataDelegated())
    {
        device_only_variable_ =
            device_only_variable_keeper_
                .createPtr<DeviceOnlyDiscreteVariable<DataType>>(this);
    }
    return device_only_variable_->DeviceOnlyDataField();
}
//=================================================================================================//
template <typename DataType>
void DiscreteVariable<DataType>::reallocateDataOnDevice(UnsignedInt tentative_size)
{
    reallocateData(tentative_size);
    device_only_variable_->reallocateData(this);
}
//=================================================================================================//
} // namespace SPH

#endif // SPHINXSYS_VARIABLE_SYCL_HPP