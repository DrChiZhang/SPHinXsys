/**
 * @file time_window_method.hpp
 * @author	Chi Zhang
 */

#pragma once

#include "time_window_method.h"

namespace SPH
{
//=================================================================================================//
template <class ObserveMethodType>
template <typename... Args>
RegressionTestTimeWindow<ObserveMethodType>::RegressionTestTimeWindow(Args &&...args)
    : ObserveMethodType(std::forward<Args>(args)...),
      reference_filefullpath_(this->io_environment_.InputFolder() + "/" + this->dynamics_identifier_name_ +
                              "_" + this->quantity_name_ + "_time_window.xml")
{
    if (!this->sph_system_.GenerateRegressionData() && !fs::exists(reference_filefullpath_))
        reportError("the reference file " + reference_filefullpath_ + " is missing");
}
//=================================================================================================//
template <class ObserveMethodType>
void RegressionTestTimeWindow<ObserveMethodType>::reportError(const std::string &message) const
{
    std::cout << "\n Error: " << message << "." << std::endl;
    std::cout << __FILE__ << ':' << __LINE__ << std::endl;
    exit(1);
}
//=================================================================================================//
template <class ObserveMethodType>
void RegressionTestTimeWindow<ObserveMethodType>::writeToFile(size_t iteration_step)
{
    ObserveMethodType::writeToFile(iteration_step);
    const Real *observed = this->getObservedQuantity();
    time_.push_back(this->sv_physical_time_->getValue());
    record_.emplace_back(observed, observed + this->NumberOfObservedQuantity());
}
//=================================================================================================//
template <class ObserveMethodType>
typename RegressionTestTimeWindow<ObserveMethodType>::Averages
RegressionTestTimeWindow<ObserveMethodType>::computeAverages(Real end_time, size_t number_of_windows) const
{
    const size_t observations = record_.empty() ? 0 : record_.front().size();
    const double window_size = double(end_time) / double(number_of_windows);
    StdVec<StdVec<double>> integral(number_of_windows, StdVec<double>(observations, 0.0));
    StdVec<double> duration(number_of_windows, 0.0);

    for (size_t l = 1; l < time_.size(); ++l)
    {
        // The interval between two snapshots belongs to the window where its center is.
        const double interval = double(time_[l]) - double(time_[l - 1]);
        const double center = 0.5 * (double(time_[l]) + double(time_[l - 1]));
        const size_t window = size_t(SMAX(center, 0.0) / window_size);
        if (window >= number_of_windows)
            continue;
        duration[window] += interval;
        for (size_t k = 0; k != observations; ++k)
            integral[window][k] += 0.5 * interval * (double(record_[l][k]) + double(record_[l - 1][k]));
    }

    Averages averages(number_of_windows, StdVec<Real>(observations, 0.0));
    for (size_t w = 0; w != number_of_windows; ++w)
    {
        if (duration[w] < 0.5 * window_size)
            reportError("time window " + std::to_string(w) + " of " + this->quantity_name_ +
                        " is not covered by the observations");
        for (size_t k = 0; k != observations; ++k)
            averages[w][k] = Real(integral[w][k] / duration[w]);
    }
    return averages;
}
//=================================================================================================//
template <class ObserveMethodType>
void RegressionTestTimeWindow<ObserveMethodType>::generateDataBase(Real end_time, size_t number_of_windows)
{
    const Averages averages = computeAverages(end_time, number_of_windows);
    const size_t observations = averages.front().size();

    XmlParser reference("time_window_reference", "time_window_reference");
    if (fs::exists(reference_filefullpath_))
    {
        reference.loadXmlFile(reference_filefullpath_);
        Real old_end_time(0);
        size_t old_windows(0), old_observations(0);
        reference.queryAttributeValue(reference.first_element_, "end_time", old_end_time);
        reference.queryAttributeValue(reference.first_element_, "windows", old_windows);
        reference.queryAttributeValue(reference.first_element_, "observations", old_observations);
        if (old_end_time != end_time || old_windows != number_of_windows || old_observations != observations)
            reportError("the windows or observations differ from those in " + reference_filefullpath_);
    }
    else
    {
        reference.setAttributeToElement(reference.first_element_, "end_time", end_time);
        reference.setAttributeToElement(reference.first_element_, "windows", number_of_windows);
        reference.setAttributeToElement(reference.first_element_, "observations", observations);
    }

    TinyXMLElement *run = reference.first_element_->InsertNewChildElement("Run");
    for (size_t w = 0; w != number_of_windows; ++w)
        reference.setColumnToElement<Real>(run, "Window_" + std::to_string(w), observations,
                                           [&](size_t k)
                                           { return averages[w][k]; });
    reference.writeToXmlFile(reference_filefullpath_);
    std::cout << "A reference run of " << this->quantity_name_ << " is added." << std::endl;
}
//=================================================================================================//
template <class ObserveMethodType>
void RegressionTestTimeWindow<ObserveMethodType>::testResult(Real scatter_factor, Real relative_tolerance)
{
    XmlParser reference("time_window_reference");
    reference.loadXmlFile(reference_filefullpath_);
    Real end_time(0);
    size_t windows(0), observations(0);
    reference.queryAttributeValue(reference.first_element_, "end_time", end_time);
    reference.queryAttributeValue(reference.first_element_, "windows", windows);
    reference.queryAttributeValue(reference.first_element_, "observations", observations);
    if (observations != this->NumberOfObservedQuantity())
        reportError("the number of observations differs from that in " + reference_filefullpath_);

    StdVec<Averages> runs;
    for (TinyXMLElement *run = reference.first_element_->FirstChildElement("Run");
         run != nullptr; run = run->NextSiblingElement("Run"))
    {
        runs.emplace_back(windows, StdVec<Real>(observations, 0.0));
        for (size_t w = 0; w != windows; ++w)
            reference.queryColumnFromElement<Real>(run, "Window_" + std::to_string(w), observations,
                                                   [&](size_t k, Real value)
                                                   { runs.back()[w][k] = value; });
    }
    const double n = double(runs.size());
    if (runs.size() < minimum_reference_runs_)
        reportError("at least " + std::to_string(minimum_reference_runs_) + " reference runs are required in " +
                    reference_filefullpath_);

    const Averages averages = computeAverages(end_time, windows);
    size_t failures = 0;
    double largest_ratio = 0.0;
    for (size_t k = 0; k != observations; ++k)
    {
        StdVec<double> mean(windows, 0.0), deviation(windows, 0.0);
        double scale = 0.0;
        for (size_t w = 0; w != windows; ++w)
        {
            for (const Averages &run : runs)
                mean[w] += double(run[w][k]) / n;
            for (const Averages &run : runs)
                deviation[w] += (double(run[w][k]) - mean[w]) * (double(run[w][k]) - mean[w]);
            // the mean of the reference runs is also uncertain
            deviation[w] = std::sqrt(deviation[w] / (n - 1.0) * (1.0 + 1.0 / n));
            scale = SMAX(scale, std::abs(mean[w]));
        }
        for (size_t w = 0; w != windows; ++w)
        {
            const double tolerance = double(scatter_factor) * deviation[w] + double(relative_tolerance) * scale;
            const double difference = std::abs(double(averages[w][k]) - mean[w]);
            largest_ratio = SMAX(largest_ratio, difference / (tolerance + double(TinyReal)));
            if (!(difference <= tolerance)) // also true for NaN
            {
                failures++;
                std::cout << "The average of " << this->quantity_name_ << "[" << k << "] in time window " << w
                          << " is " << averages[w][k] << ", but " << mean[w] << " +- " << tolerance
                          << " is expected." << std::endl;
            }
        }
    }

    if (failures != 0)
    {
        std::cout << "The result of " << this->quantity_name_ << " is not correct: " << failures << " of "
                  << windows * observations << " time-window averages are beyond the tolerance!" << std::endl;
        exit(1);
    }
    std::cout << "The result of " << this->quantity_name_ << " is correct based on the time-window regression test! "
              << "The largest difference is " << largest_ratio << " of the tolerance." << std::endl;
}
//=================================================================================================//
} // namespace SPH
