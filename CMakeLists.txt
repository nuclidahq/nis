cmake_minimum_required (VERSION 3.20)

project (NIS)

# cmake options
option(BUILD_TESTS "Build unit tests" ON)
option(BUILD_PY_API "Build python bindings" OFF)
option(BUILD_TOOLS "Build the nis programs" ON)
option(USE_SYSTEM_CATCH2 "Use a pre-installed version of Catch2" OFF)
option(ENABLE_COVERAGE "Build with gcov line coverage (GCC or Clang)" OFF)
# Set release build by default
set (CMAKE_BUILD_TYPE Release CACHE STRING "Select which configuration to build.")

set (NIS_LIB_NAME nislib)

set (SOURCE_DIR_BASE ${CMAKE_CURRENT_LIST_DIR}/src)
set (THIRD_PARTY_DIR ${CMAKE_CURRENT_LIST_DIR}/dependencies)
set (NIS_BUILD_DIR ${CMAKE_BINARY_DIR})

# Get the NIS version, set in .VERSION file
file ( STRINGS "${CMAKE_SOURCE_DIR}/.VERSION" VERSION )
string( REPLACE "." ";" VERSION_LIST ${VERSION} )
list(GET VERSION_LIST 0 VERSION_MAJOR)
list(GET VERSION_LIST 1 VERSION_MINOR)
list(GET VERSION_LIST 2 VERSION_PATCH)
set(NIS_PROJECT_VERSION "${VERSION_MAJOR}.${VERSION_MINOR}.${VERSION_PATCH}")
message ( STATUS "CMake build configuration for NIS ${NIS_PROJECT_VERSION}" )

# C++ standard
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED YES)
set(CMAKE_CXX_EXTENSIONS OFF)

# Keep the assertions in a release build: CMake adds NDEBUG, which removes them. Without the size checks of Eigen,
# a vector of the wrong size (e.g. from Python) gives a wrong result with no message.
string(REGEX REPLACE "[/-]DNDEBUG" "" CMAKE_CXX_FLAGS_RELEASE "${CMAKE_CXX_FLAGS_RELEASE}")

if(ENABLE_COVERAGE AND NOT MSVC)
    add_compile_options(--coverage)
    add_link_options(--coverage)
endif()

# Third-party header-only include paths
set(CLI_INCLUDES ${THIRD_PARTY_DIR}/CLI11/include)
set(ENDFTK_INCLUDES ${THIRD_PARTY_DIR}/ENDFtk/src)
set(FASTFLOAT_INCLUDES ${THIRD_PARTY_DIR}/fast_float/include)
set(RANGE_INCLUDES ${THIRD_PARTY_DIR}/range-v3/include)
set(TOOLS_INCLUDES ${THIRD_PARTY_DIR}/tools/src)
set(SPDLOG_INCLUDES ${THIRD_PARTY_DIR}/spdlog/include)
set(EIGEN_INCLUDES ${THIRD_PARTY_DIR}/eigen/)

# Set the output directories
set(CMAKE_LIBRARY_OUTPUT_DIRECTORY lib)
set(CMAKE_ARCHIVE_OUTPUT_DIRECTORY lib)
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY bin)

set(LINK_SEARCH_START_STATIC TRUE)
set(LINK_SEARCH_END_STATIC TRUE)

if(BUILD_TESTS)
    if(USE_SYSTEM_CATCH2)
        find_package(Catch2 3 REQUIRED)
    else()
        add_subdirectory(${THIRD_PARTY_DIR}/Catch2)
    endif()
endif(BUILD_TESTS)

# find python
if(BUILD_PY_API)
    set(Python_VIRTUALENV FIRST)

    # give -DPython_EXECUTABLE=/path/to/python to build for that python
    # (pip and uv do this when they build the package from pyproject.toml)
    find_package(Python 3 COMPONENTS Interpreter Development.Module REQUIRED)
    set(PYBIND11_FINDPYTHON ON)
    find_package(pybind11 CONFIG REQUIRED)

    message(STATUS "Using PyBind")
    set(PYBIND_INC_DIR ${PYBIND_INCLUDES})

    # python output directory
    set(PY_OUTPUT_DIR ${NIS_BUILD_DIR}/bin/python3)
endif()

# sources
add_subdirectory(src)
