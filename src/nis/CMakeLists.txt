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

add_library(${NIS_LIB_NAME} ${NIS_CPP_SOURCES} )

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
