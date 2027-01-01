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
 * @file 	io_environment.h
 * @brief 	environment for IO.
 * @author	Xiangyu Hu
 */

#ifndef IO_ENVIRONMENT_H
#define IO_ENVIRONMENT_H

#include "ownership.h"

#include <spdlog/spdlog.h>

#include <filesystem>
#include <fstream>
#include <iomanip>
#include <memory>
#include <sstream>
namespace fs = std::filesystem;

namespace SPH
{
class SPHSystem;
class ParameterizationIO;

/**
 * @class IOEnvironment
 * @brief The folders for input, output, restart and particle reload files.
 * @details Each SPHSystem has its own one. Folders are only created when a file is written.
 * Existing files are never moved or deleted, but those with the same name are overwritten.
 */
class IOEnvironment
{
  private:
    UniquePtrKeeper<ParameterizationIO> parameterization_io_keeper_;

  public:
    IOEnvironment();
    ~IOEnvironment();
    /** The parameters are not copied. */
    void copyFolders(const IOEnvironment &another);
    ParameterizationIO *defineParameterizationIO();
    void appendOutputFolder(const std::string &append_name) { output_folder_ += "_" + append_name; };
    void resetInputFolder(const std::string &new_name) { input_folder_ = new_name; };
    void resetOutputFolder(const std::string &new_name) { output_folder_ = new_name; };
    void resetRestartFolder(const std::string &new_name) { restart_folder_ = new_name; };
    void resetReloadFolder(const std::string &new_name) { reload_folder_ = new_name; };

    /** The names only, the folders may not exist. */
    std::string InputFolder() const { return input_folder_; }
    std::string OutputFolderName() const { return output_folder_; }
    std::string RestartFolder() const { return restart_folder_; }
    std::string ReloadFolder() const { return reload_folder_; }
    /** To be used for writing files, the folder is created if it does not exist. */
    std::string OutputFolder() const;
    static void createFolderOfFile(const std::string &filefullpath);

  protected:
    std::string input_folder_;
    std::string output_folder_;
    std::string restart_folder_;
    std::string reload_folder_;
};

namespace IO
{
/** The environment for a new system, which starts with the folders of the default one. */
SharedPtr<IOEnvironment> createEnvironment();
/** For objects without a system, e.g. shapes: the environment of the latest system
 *  which still exists, or the default one of the process if there is none. */
IOEnvironment &getEnvironment();
IOEnvironment &initEnvironment(); // same as getEnvironment()
/** The logger is shared by all systems. Without one given, it writes to the file sphinxsys.log. */
std::shared_ptr<spdlog::logger> initLogger();
std::shared_ptr<spdlog::logger> getLogger(); // same as initLogger()
/** Use the logger of the host program, to be called before creating shapes and systems. */
void setLogger(std::shared_ptr<spdlog::logger> given_logger);
} // namespace IO

} // namespace SPH
#endif // IO_ENVIRONMENT_H
