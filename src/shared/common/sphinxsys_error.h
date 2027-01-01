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
 * @file 	sphinxsys_error.h
 * @brief 	The exception thrown by the library instead of ending the process,
 * so that a host program, e.g. a Python session, is able to handle the error.
 * @author	Chi Zhang and Xiangyu Hu
 */

#ifndef SPHINXSYS_ERROR_H
#define SPHINXSYS_ERROR_H

#include <exception>
#include <iostream>
#include <sstream>
#include <string>

namespace SPH
{
/**
 * @class SPHError
 * @brief Usage: throw SPHError(__FILE__, __LINE__) << "body " << name << " not found";
 * The location is added at the end of the message. Only for host code.
 */
class SPHError : public std::exception
{
    std::string message_, location_, what_;

  public:
    SPHError(const char *file, int line)
        : location_(std::string("\n") + file + ":" + std::to_string(line)), what_(location_)
    {
        std::cout.flush(); // not done by the runtime when the exception is not caught
    };

    template <typename T>
    SPHError &operator<<(const T &value)
    {
        std::ostringstream stream;
        stream << value;
        message_ += stream.str();
        what_ = message_ + location_;
        return *this;
    };

    const std::string &Message() const noexcept { return message_; };
    const char *what() const noexcept override { return what_.c_str(); };
};
} // namespace SPH
#endif // SPHINXSYS_ERROR_H
