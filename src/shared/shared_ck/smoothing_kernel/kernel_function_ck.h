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
 * @file kernel_function_ck.h
 * @brief The normalized smoothing kernel functions used in computing kernels.
 * @details The functions are evaluated directly, other than being interpolated from a table,
 * as this is exact and needs no memory access. Only the distance within the kernel support is valid.
 * @author	Xiangyu Hu
 */

#ifndef KERNEL_FUNCTION_CK_H
#define KERNEL_FUNCTION_CK_H

#include "base_kernel.h"

namespace SPH
{
class KernelFunctionCK
{
    enum class FunctionType
    {
        WendlandC2,
        CubicBSpline,
        LaguerreGauss,
        Quadratic,
        Hyperbolic
    };

  public:
    explicit KernelFunctionCK(Kernel &kernel);

    inline Real normalized_W(Real q) const
    {
        if (function_type_ == FunctionType::WendlandC2)
        {
            const Real s = Real(1) - Real(0.5) * q;
            return s * s * s * s * (Real(1) + Real(2) * q);
        }
        return otherW(q);
    };

    inline Real normalized_dW(Real q) const
    {
        if (function_type_ == FunctionType::WendlandC2)
        {
            const Real s = q - Real(2);
            return Real(0.625) * s * s * s * q;
        }
        return other_dW(q);
    };

    inline Real normalized_d2W(Real q) const
    {
        if (function_type_ == FunctionType::WendlandC2)
        {
            const Real s = q - Real(2);
            return Real(1.25) * s * s * (Real(2) * q - Real(1));
        }
        return other_d2W(q);
    };

    inline Real KernelSize() const { return kernel_size_; };

  protected:
    FunctionType function_type_;
    Real kernel_size_;
    Real dimension_factor_1D_, dimension_factor_2D_, dimension_factor_3D_;

  private:
    inline Real otherW(Real q) const
    {
        const Real s = Real(2) - q;
        switch (function_type_)
        {
        case FunctionType::CubicBSpline:
            return q < Real(1) ? Real(1) - Real(1.5) * q * q * (Real(1) - Real(0.5) * q)
                               : Real(0.25) * s * s * s;
        case FunctionType::LaguerreGauss:
            return (Real(1) - q * q + q * q * q * q / Real(6)) * math::exp(-q * q);
        case FunctionType::Quadratic:
            return Real(5) * (Real(3) * q * q - Real(12) * q + Real(12)) / Real(64);
        default: // Hyperbolic
            return q < Real(1) ? Real(6) - Real(6) * q + q * q * q : s * s * s;
        }
    };

    inline Real other_dW(Real q) const
    {
        const Real s = Real(2) - q;
        switch (function_type_)
        {
        case FunctionType::CubicBSpline:
            return q < Real(1) ? Real(2.25) * q * q - Real(3) * q : -Real(0.75) * s * s;
        case FunctionType::LaguerreGauss:
            return (-q * q * q * q * q / Real(3) + Real(8) * q * q * q / Real(3) - Real(4) * q) *
                   math::exp(-q * q);
        default: // Quadratic and Hyperbolic, the same as in the corresponding kernel classes
            return q < Real(1) ? Real(3) * q * q - Real(6) : -s * s;
        }
    };

    inline Real other_d2W(Real q) const
    {
        const Real s = Real(2) - q;
        switch (function_type_)
        {
        case FunctionType::CubicBSpline:
            return q < Real(1) ? Real(4.5) * q - Real(3) : Real(1.5) * s;
        case FunctionType::LaguerreGauss:
        {
            const Real q2 = q * q;
            return (Real(2) * q2 * q2 * q2 / Real(3) - Real(7) * q2 * q2 + Real(16) * q2 - Real(4)) *
                   math::exp(-q2);
        }
        default: // Quadratic and Hyperbolic, the same as in the corresponding kernel classes
            return q < Real(1) ? Real(6) * q : Real(2) * s;
        }
    };
};
} // namespace SPH
#endif // KERNEL_FUNCTION_CK_H
