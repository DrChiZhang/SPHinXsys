#ifndef MESH_ITERATOR_SYCL_HPP
#define MESH_ITERATOR_SYCL_HPP

#include "implementation_sycl.h"
#include "mesh_iterators.h"

namespace SPH
{
//=================================================================================================//
template <typename FunctionOnData>
void package_for(const ParallelDevicePolicy &par_device, UnsignedInt start_index,
                 UnsignedInt end_index, const FunctionOnData &function)
{
    execution_instance.launch(end_index - start_index,
                              [=](size_t i)
                              { function(i + start_index); });
}
//=================================================================================================//
} // namespace SPH
#endif