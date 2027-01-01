#include "kernel_function_ck.h"
#include "sphinxsys_error.h"

#include <iostream>
#include <string>

namespace SPH
{
//=================================================================================================//
KernelFunctionCK::KernelFunctionCK(Kernel &kernel)
    : function_type_(FunctionType::WendlandC2), kernel_size_(kernel.KernelSize()),
      dimension_factor_1D_(kernel.DimensionFactor1D()),
      dimension_factor_2D_(kernel.DimensionFactor2D()),
      dimension_factor_3D_(kernel.DimensionFactor3D())
{
    // a tabulated kernel only interpolates the original one, which is evaluated directly here
    const std::string tabulated = "Tabulated";
    std::string name = kernel.Name();
    if (name.rfind(tabulated, 0) == 0)
        name.erase(0, tabulated.size());

    if (name == "Wendland2CKernel")
        function_type_ = FunctionType::WendlandC2;
    else if (name == "CubicBSpline")
        function_type_ = FunctionType::CubicBSpline;
    else if (name == "LaguerreGauss")
        function_type_ = FunctionType::LaguerreGauss;
    else if (name == "QuadraticKernel")
        function_type_ = FunctionType::Quadratic;
    else if (name == "HyperbolicKernel")
        function_type_ = FunctionType::Hyperbolic;
    else
    {
        throw SPHError(__FILE__, __LINE__) << "the kernel '" << name
            << "' is not available for computing kernels, add it in KernelFunctionCK";
    }
}
//=================================================================================================//
} // namespace SPH
