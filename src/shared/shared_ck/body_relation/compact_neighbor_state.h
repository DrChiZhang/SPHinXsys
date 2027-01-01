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
 * @file 	compact_neighbor_state.h
 * @brief 	Compact copies of neighbor states for device computing.
 * @details The states of the neighbors are scattered in the device memory, and loading them
 * takes most of the time of an interaction. Here, fewer bytes are loaded with aligned instructions.
 * The copies are only valid within the dynamics step in which they are written for all particles,
 * e.g. in the initialization, before they are used in the interaction.
 */

#ifndef COMPACT_NEIGHBOR_STATE_H
#define COMPACT_NEIGHBOR_STATE_H

#include "base_data_type_package.h"
#include "ownership.h"
#include "sphinxsys_variable.h"

namespace SPH
{
/** A vector and a scalar in four successive values. */
class alignas(4 * sizeof(Real)) VectorAndScalar
{
    Real data_[4] = {Real(0), Real(0), Real(0), Real(0)};

  public:
    VectorAndScalar() {};
    VectorAndScalar(const Vecd &vector, Real scalar)
    {
        for (int k = 0; k != Dimensions; ++k)
            data_[k] = vector[k];
        data_[3] = scalar;
    };
    inline Vecd Vector() const
    {
        Vecd vector;
        for (int k = 0; k != Dimensions; ++k)
            vector[k] = data_[k];
        return vector;
    };
    inline Real Scalar() const { return data_[3]; };
};

template <class ExecutionPolicy, typename DataType>
inline DataType *delegatedIfUsed(const ExecutionPolicy &ex_policy, UniquePtr<DiscreteVariable<DataType>> &variable)
{
    return variable ? variable->DelegatedData(ex_policy) : nullptr;
}

/** Only the symmetric part of the matrix is kept. */
class CompactSymmetricMatrix
{
    Real diagonal_[Dimensions] = {};
    Real off_diagonal_[Dimensions * (Dimensions - 1) / 2] = {};

  public:
    CompactSymmetricMatrix() {};
    explicit CompactSymmetricMatrix(const Matd &matrix)
    {
        int n = 0;
        for (int i = 0; i != Dimensions; ++i)
        {
            diagonal_[i] = matrix(i, i);
            for (int j = i + 1; j != Dimensions; ++j)
                off_diagonal_[n++] = Real(0.5) * (matrix(i, j) + matrix(j, i));
        }
    };
    inline Vecd operator*(const Vecd &vector) const
    {
        Vecd result;
        for (int i = 0; i != Dimensions; ++i)
            result[i] = diagonal_[i] * vector[i];
        int n = 0;
        for (int i = 0; i != Dimensions; ++i)
            for (int j = i + 1; j != Dimensions; ++j)
            {
                result[i] += off_diagonal_[n] * vector[j];
                result[j] += off_diagonal_[n++] * vector[i];
            }
        return result;
    };
};
} // namespace SPH
#endif // COMPACT_NEIGHBOR_STATE_H
