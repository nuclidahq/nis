project (${NIS_LIB_NAME})

set(NIS_CPP_SOURCES
    data/decay.cpp
    data/fission_yields.cpp
    data/reaction.cpp
    data/reaction_gradient.cpp
    endf/core.cpp
    endf/decay.cpp
    endf/fission_yields.cpp
    endf/reaction.cpp
    endf/reaction_cache.cpp
    solver.cpp
    uncertainty/linear.cpp
    uncertainty/linear_adjoint.cpp
    uncertainty/linear_forward.cpp
    uncertainty/linear_problem.cpp
    uncertainty/linear_results.cpp
    uncertainty/montecarlo.cpp
    uncertainty/parameters.cpp
    uncertainty/reaction_file.cpp
    zai.cpp
)

add_library(${NIS_LIB_NAME} ${NIS_CPP_SOURCES})

target_include_directories(${NIS_LIB_NAME}
    PUBLIC
        ${SOURCE_DIR_BASE}
        ${FASTFLOAT_INCLUDES}
        ${TOOLS_INCLUDES}
        ${SPDLOG_INCLUDES}
        ${RANGE_INCLUDES}
        ${EIGEN_INCLUDES}
        ${ENDFTK_INCLUDES}
)

if(MSVC)
    # Windows (Visual Studio): standard C++ mode, large object files (ENDFtk) and UTF-8 sources
    target_compile_options(${NIS_LIB_NAME} PUBLIC /W3 /EHsc /permissive- /bigobj /utf-8 /Zc:__cplusplus)
else()
    target_compile_options(${NIS_LIB_NAME} PUBLIC -Wall -Wextra -Wpedantic -Wno-unused-parameter)
    # range-v3 0.11 does not compile with GCC 13 or later without this ("changes meaning" error)
    if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU" AND CMAKE_CXX_COMPILER_VERSION VERSION_GREATER_EQUAL 13)
        target_compile_options(${NIS_LIB_NAME} PUBLIC -Wno-changes-meaning)
    endif()
endif()

set_target_properties(${NIS_LIB_NAME}
    PROPERTIES OUTPUT_NAME ${NIS_LIB_NAME}
    VERSION ${NIS_PROJECT_VERSION}
    POSITION_INDEPENDENT_CODE TRUE
    LIBRARY_OUTPUT_DIRECTORY ${NIS_BUILD_DIR}/lib
    ARCHIVE_OUTPUT_DIRECTORY ${NIS_BUILD_DIR}/lib
)

# the uncertainty propagation uses std::thread
find_package(Threads REQUIRED)
target_link_libraries(${NIS_LIB_NAME} PUBLIC Threads::Threads)
