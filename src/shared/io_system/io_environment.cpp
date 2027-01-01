
#include "io_environment.h"

#include "parameterization.h"
#include "spdlog/sinks/rotating_file_sink.h"

#include <mutex>
#include <vector>

namespace SPH
{
//=============================================================================================//
IOEnvironment::~IOEnvironment() = default;
//=============================================================================================//
IOEnvironment::IOEnvironment()
    : input_folder_("./input"), output_folder_("./output"),
      restart_folder_("./restart"), reload_folder_("./reload") {}
//=============================================================================================//
void IOEnvironment::copyFolders(const IOEnvironment &another)
{
    input_folder_ = another.input_folder_;
    output_folder_ = another.output_folder_;
    restart_folder_ = another.restart_folder_;
    reload_folder_ = another.reload_folder_;
}
//=============================================================================================//
std::string IOEnvironment::OutputFolder() const
{
    fs::create_directories(output_folder_);
    return output_folder_;
}
//=============================================================================================//
void IOEnvironment::createFolderOfFile(const std::string &filefullpath)
{
    fs::path folder = fs::path(filefullpath).parent_path();
    if (!folder.empty())
    {
        fs::create_directories(folder);
    }
}
//=============================================================================================//
ParameterizationIO *IOEnvironment::defineParameterizationIO()
{
    return parameterization_io_keeper_.createPtr<ParameterizationIO>(input_folder_);
}
//=============================================================================================//
namespace IO
{
//=============================================================================================//
namespace
{
std::mutex environment_mutex;
std::vector<std::weak_ptr<IOEnvironment>> system_environments; // in the order of creation

IOEnvironment &defaultEnvironment()
{
    static IOEnvironment default_environment;
    return default_environment;
}
} // namespace
//=============================================================================================//
SharedPtr<IOEnvironment> createEnvironment()
{
    SharedPtr<IOEnvironment> environment = makeShared<IOEnvironment>();
    std::lock_guard<std::mutex> lock(environment_mutex);
    environment->copyFolders(defaultEnvironment());
    system_environments.push_back(environment);
    return environment;
}
//=============================================================================================//
IOEnvironment &getEnvironment()
{
    std::lock_guard<std::mutex> lock(environment_mutex);
    while (!system_environments.empty())
    {
        // the system keeps its environment during its lifetime
        if (SharedPtr<IOEnvironment> environment = system_environments.back().lock())
        {
            return *environment;
        }
        system_environments.pop_back();
    }
    return defaultEnvironment();
}
//=============================================================================================//
IOEnvironment &initEnvironment()
{
    return getEnvironment();
}
//=================================================================================================//
namespace
{
std::mutex logger_mutex;
std::shared_ptr<spdlog::logger> logger;
} // namespace
//=================================================================================================//
std::shared_ptr<spdlog::logger> initLogger()
{
    std::lock_guard<std::mutex> lock(logger_mutex);
    if (!logger)
    {
        // rotating files with 5 MB size max and 3 files, the settings of other loggers are not changed
        auto sink = std::make_shared<spdlog::sinks::rotating_file_sink_mt>("sphinxsys.log", 1048576 * 5, 3);
        logger = std::make_shared<spdlog::logger>("sphinxsys_logger", sink);
        logger->set_pattern("[%Y-%m-%d %H:%M:%S] [%l] [thread %t] %v");
        logger->flush_on(spdlog::level::trace);
    }
    return logger;
}
//=================================================================================================//
std::shared_ptr<spdlog::logger> getLogger()
{
    return initLogger();
}
//=================================================================================================//
void setLogger(std::shared_ptr<spdlog::logger> given_logger)
{
    std::lock_guard<std::mutex> lock(logger_mutex);
    logger = std::move(given_logger);
}
//=================================================================================================//
} // namespace IO
//=================================================================================================//
} // namespace SPH
