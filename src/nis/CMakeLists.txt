project (${NIS_LIB_NAME})

set(NIS_CPP_SOURCES
    data/decay.cpp
    data/fission_yields.cpp
    data/reaction.cpp
    endf/core.cpp
    endf/decay.cpp
    endf/fission_yields.cpp
    endf/reaction.cpp
    io/reaction_cache.cpp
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
