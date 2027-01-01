# The Python package is created in <build folder>/python/hyle, to be used with PYTHONPATH=<build folder>/python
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

set(HYLE_PYTHON_PACKAGE ${CMAKE_BINARY_DIR}/python/hyle)
pybind11_add_module(hyle_python MODULE NO_EXTRAS src/module.cpp src/fluid_environments.cpp)
target_link_libraries(hyle_python PRIVATE sphinxsys_3d)
set_target_properties(hyle_python PROPERTIES
    OUTPUT_NAME _hyle
    LIBRARY_OUTPUT_DIRECTORY ${HYLE_PYTHON_PACKAGE})
add_custom_command(TARGET hyle_python POST_BUILD
    COMMAND ${CMAKE_COMMAND} -E copy_directory ${CMAKE_CURRENT_SOURCE_DIR}/hyle ${HYLE_PYTHON_PACKAGE})

if(SPHINXSYS_BUILD_TESTS)
    add_test(NAME test_python COMMAND ${Python_EXECUTABLE} -m unittest discover -v -s ${CMAKE_CURRENT_SOURCE_DIR}/tests
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
    set_tests_properties(test_python PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/python;PYTHONDONTWRITEBYTECODE=1")
endif()
