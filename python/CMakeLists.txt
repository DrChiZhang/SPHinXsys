# The Python package is created in <build folder>/python/sphinxsys, to be used with PYTHONPATH=<build folder>/python
if(NOT SPHINXSYS_3D)
    message(FATAL_ERROR "The Python module requires SPHINXSYS_3D.")
endif()

find_package(Python 3.8 REQUIRED COMPONENTS Interpreter Development.Module)

if(NOT pybind11_DIR)
    execute_process(COMMAND ${Python_EXECUTABLE} -m pybind11 --cmakedir
        OUTPUT_VARIABLE pybind11_DIR OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
endif()
set(PYBIND11_FINDPYTHON ON)
find_package(pybind11 CONFIG REQUIRED)

set(SPHINXSYS_PYTHON_PACKAGE ${CMAKE_BINARY_DIR}/python/sphinxsys)
pybind11_add_module(sphinxsys_python MODULE NO_EXTRAS src/module.cpp src/fluid_environments.cpp)
target_link_libraries(sphinxsys_python PRIVATE sphinxsys_3d)
set_target_properties(sphinxsys_python PROPERTIES
    OUTPUT_NAME _sphinxsys
    LIBRARY_OUTPUT_DIRECTORY ${SPHINXSYS_PYTHON_PACKAGE})
add_custom_command(TARGET sphinxsys_python POST_BUILD
    COMMAND ${CMAKE_COMMAND} -E copy_directory ${CMAKE_CURRENT_SOURCE_DIR}/sphinxsys ${SPHINXSYS_PYTHON_PACKAGE})

if(SPHINXSYS_BUILD_TESTS)
    add_test(NAME test_python COMMAND ${Python_EXECUTABLE} -m unittest discover -v -s ${CMAKE_CURRENT_SOURCE_DIR}/tests
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
    set_tests_properties(test_python PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/python;PYTHONDONTWRITEBYTECODE=1")
endif()
