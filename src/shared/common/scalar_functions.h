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
 * @file 	scalar_functions.h
 * @brief 	Base scalar function definition.
 * @author	Chi Zhang and Xiangyu Hu
 */
#ifndef SCALAR_FUNCTIONS_H
#define SCALAR_FUNCTIONS_H

#include "base_data_type.h"

#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <random>

namespace SPH
{

template <class T>
inline T SMIN(T a1, T a2)
{
    return (a1 <= a2 ? a1 : a2);
}

template <class T>
inline T SMIN(T a1, T a2, T a3)
{
    return SMIN(a1, SMIN(a2, a3));
}

template <class T>
inline T SMIN(T a1, T a2, T a3, T a4)
{
    return SMIN(SMIN(a1, a2), SMIN(a3, a4));
}

template <class T>
inline T SMIN(T a1, T a2, T a3, T a4, T a5)
{
    return SMIN(SMIN(a1, a2), SMIN(a3, a4), a5);
}

template <class T>
inline T SMIN(T a1, T a2, T a3, T a4, T a5, T a6)
{
    return SMIN(SMIN(a1, a2), SMIN(a3, a4), SMIN(a5, a6));
}

template <class T>
inline T SMAX(T a1, T a2)
{
    return (a1 >= a2 ? a1 : a2);
}

template <class T>
inline T SMAX(T a1, T a2, T a3)
{
    return SMAX(a1, SMAX(a2, a3));
}

template <class T>
inline T SMAX(T a1, T a2, T a3, T a4)
{
    return SMAX(SMAX(a1, a2), SMAX(a3, a4));
}

template <class T>
inline T SMAX(T a1, T a2, T a3, T a4, T a5)
{
    return SMAX(SMAX(a1, a2), SMAX(a3, a4), a5);
}

template <class T>
inline T SMAX(T a1, T a2, T a3, T a4, T a5, T a6)
{
    return SMAX(SMAX(a1, a2), SMAX(a3, a4), SMAX(a5, a6));
}

template <class T>
inline void update_minmax(T a1, T &amin, T &amax)
{
    amin = SMIN(a1, amin);
    amax = SMAX(a1, amax);
}

template <class T>
inline void update_minmax(T a1, T a2, T &amin, T &amax)
{
    if (a1 > a2)
    {
        amin = a2;
        amax = a1;
    }
    else
    {
        amin = a1;
        amax = a2;
    }
}

template <class T>
inline T ABS(const T &x)
{
    return SMAX(x, -x);
}

template <class T>
inline T SGN(const T &x)
{
    return (x < 0) ? -1 : ((x > 0) ? 1 : 0);
}

template <class T>
inline T clamp(T a, T lower, T upper)
{
    if (a < lower)
        return lower;
    else if (a > upper)
        return upper;
    else
        return a;
}

template <class T>
inline bool Not_a_number(T a)
{
    return !std::isfinite(a);
}

inline Real harmonic_average(const Real &a, const Real &b)
{
    return 2.0 * a * b / (a + b);
}

/** Map 64 random bits to a uniform real in [0, 1). */
inline Real uniformRealFromBits(std::uint64_t bits)
{
    constexpr int digits = std::numeric_limits<Real>::digits;
    return std::ldexp(static_cast<Real>(bits >> (64 - digits)), -digits);
}

/** Random engine for serial use, with a fixed seed so that runs are reproducible.
 *  Each thread has its own engine. As the assignment of loop iterations to threads varies,
 *  per-particle random numbers in parallel loops should use hashed_rand_uniform instead. */
inline std::mt19937_64 &randomEngine()
{
    static std::atomic<std::uint64_t> number_of_engines{0};
    thread_local std::mt19937_64 engine(std::mt19937_64::default_seed + number_of_engines++);
    return engine;
}

inline Real rand_normal(Real u, Real std)
{
    std::normal_distribution<Real> distribution(u, std);
    return distribution(randomEngine());
}

inline Real rand_uniform(Real lower, Real upper)
{
    return lower + (upper - lower) * uniformRealFromBits(randomEngine()());
}

/** Combine a value into a hash with the SplitMix64 finalizer. */
inline std::uint64_t hashCombine(std::uint64_t hash, std::uint64_t value)
{
    hash = (hash ^ value) + 0x9e3779b97f4a7c15ULL;
    hash = (hash ^ (hash >> 30)) * 0xbf58476d1ce4e5b9ULL;
    hash = (hash ^ (hash >> 27)) * 0x94d049bb133111ebULL;
    return hash ^ (hash >> 31);
}

/** Stateless uniform random number determined only by the position and the two indexes,
 *  hence independent of thread scheduling. The position makes the values change
 *  when the same particle is randomized repeatedly. */
template <int N>
inline Real hashed_rand_uniform(Real lower, Real upper, const Eigen::Matrix<Real, N, 1> &position,
                                std::uint64_t index, std::uint64_t component)
{
    std::uint64_t hash = hashCombine(index, component);
    for (int l = 0; l != N; ++l)
    {
        std::uint64_t bits = 0;
        std::memcpy(&bits, &position[l], sizeof(Real));
        hash = hashCombine(hash, bits);
    }
    return lower + (upper - lower) * uniformRealFromBits(hash);
}

/** rotating axis once according to right hand rule.
 * The first_axis must be 0, 1 for 2d and 0, 1, 2 for 3d
 */
int NextAxis(int first_axis);
/** rotating axis twice  according to right hand rule.
 * The first_axis must be 0, 1 for 2d and 0, 1, 2 for 3d
 */
int NextNextAxis(int first_axis);

Real getLeftStateInWeno(Real v1, Real v2, Real v3, Real v4);
Real getRightStateInWeno(Real v1, Real v2, Real v3, Real v4);

/** linear heaviside function.*/
inline Real Heaviside(Real phi, Real half_width)
{
    Real normalized_phi = phi / half_width;
    return std::clamp(0.5 + 0.5 * normalized_phi, 0.0, 1.0);
}
} // namespace SPH
#endif // SCALAR_FUNCTIONS_H
