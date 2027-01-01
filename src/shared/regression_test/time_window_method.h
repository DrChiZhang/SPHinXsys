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
 * @file time_window_method.h
 * @brief Regression test comparing averages over time windows with the scatter of reference runs.
 * @details For chaotic flows, such as violent free-surface flows, two correct runs differ at any
 * given instant, so that a comparison instant by instant is not meaningful.
 * The averages over sufficiently long time windows are reproducible up to a scatter,
 * which is measured by a number of reference runs.
 * @author	Chi Zhang
 */

#ifndef TIME_WINDOW_METHOD_H
#define TIME_WINDOW_METHOD_H

#include "all_io.h"
#include "xml_parser.h"

namespace SPH
{
/**
 * @class RegressionTestTimeWindow
 * @brief The physical time until the end time is divided into windows of the same size.
 * A result is correct if, for each observation and window, its average differs from the mean of the reference runs by less than
 * 		scatter_factor * (standard deviation of a new run to the mean) + relative_tolerance * (largest mean of all windows).
 * The reference runs are saved individually in a single file, to which each call of generateDataBase adds one.
 */
template <class ObserveMethodType>
class RegressionTestTimeWindow : public ObserveMethodType
{
    using VariableType = decltype(ObserveMethodType::type_indicator_);
    static_assert(std::is_same_v<VariableType, Real>, "Only scalar observations are supported.");
    using Averages = StdVec<StdVec<Real>>; /**< window * observation */

    static constexpr size_t minimum_reference_runs_ = 10;
    std::string reference_filefullpath_;
    StdVec<Real> time_;           /**< physical time of the snapshots. */
    StdVec<StdVec<Real>> record_; /**< snapshot * observation. */

  public:
    template <typename... Args>
    explicit RegressionTestTimeWindow(Args &&...args);
    virtual ~RegressionTestTimeWindow() {};

    void writeToFile(size_t iteration_step = 0) override;
    /** Add the averages of the current run to the reference runs. */
    void generateDataBase(Real end_time, size_t number_of_windows);
    /** Exit with failure if the current run is not within the scatter of the reference runs. */
    void testResult(Real scatter_factor = 6.0, Real relative_tolerance = 0.01);

  private:
    Averages computeAverages(Real end_time, size_t number_of_windows) const;
    void reportError(const std::string &message) const;
};
} // namespace SPH
#endif // TIME_WINDOW_METHOD_H
