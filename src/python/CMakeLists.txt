set (NIS_PY_NAME _nispy)

set(PY_API_SOURCES
    # ${NIS_CPP_SOURCES}
    nispy.cpp
)

pybind11_add_module(${NIS_PY_NAME} MODULE ${PY_API_SOURCES})

if(APPLE)
    set ( CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -undefined dynamic_lookup")
endif()

link_directories (${NIS_BUILD_DIR}/lib)
target_link_libraries(${NIS_PY_NAME} PRIVATE pybind11::module ${NIS_LIB_NAME})
# the version of .VERSION, for nispy.__version__
target_compile_definitions(${NIS_PY_NAME} PRIVATE NISPY_VERSION="${NIS_PROJECT_VERSION}")

set_target_properties(${NIS_PY_NAME}
                      PROPERTIES OUTPUT_NAME ${NIS_PY_NAME}
                      POSITION_INDEPENDENT_CODE TRUE
                      LIBRARY_OUTPUT_DIRECTORY ${PY_OUTPUT_DIR}/nispy
                      ARCHIVE_OUTPUT_DIRECTORY ${PY_OUTPUT_DIR}/nispy
                      RUNTIME_OUTPUT_DIRECTORY ${PY_OUTPUT_DIR}/nispy
                      CXX_VISIBILITY_PRESET "hidden"
                      CUDA_VISIBILITY_PRESET "hidden")

# link time optimisation, not on Windows: clang-cl needs lld for it
if(NOT MSVC)
    set_target_properties(${NIS_PY_NAME} PROPERTIES INTERPROCEDURAL_OPTIMIZATION ON)
endif()

# The package nispy: the compiled module _nispy, the Python files of src/python/nispy, and in nispy/_nisdata
# the download and processing code of processing/nisdata (one copy of the code, in processing/nisdata)
set(NISPY_FILES ${CMAKE_CURRENT_SOURCE_DIR}/nispy/__init__.py ${CMAKE_CURRENT_SOURCE_DIR}/nispy/_data.py
    ${CMAKE_CURRENT_SOURCE_DIR}/nispy/_units.py
    ${CMAKE_CURRENT_SOURCE_DIR}/nispy/_names.py ${CMAKE_CURRENT_SOURCE_DIR}/nispy/_spectra.py
    ${CMAKE_CURRENT_SOURCE_DIR}/nispy/_materials.py ${CMAKE_CURRENT_SOURCE_DIR}/nispy/_reactions.py
    ${CMAKE_CURRENT_SOURCE_DIR}/nispy/_library.py ${CMAKE_CURRENT_SOURCE_DIR}/nispy/_process.py
    ${CMAKE_CURRENT_SOURCE_DIR}/nispy/_results.py
    ${CMAKE_CURRENT_SOURCE_DIR}/nispy/_inventory.py
    ${CMAKE_CURRENT_SOURCE_DIR}/nispy/_sensitivity.py)
set(NISDATA_DIR ${CMAKE_SOURCE_DIR}/processing/nisdata)
set(NISPY_NISDATA_FILES ${CMAKE_CURRENT_SOURCE_DIR}/nispy/_nisdata/__init__.py
    ${NISDATA_DIR}/custom.py ${NISDATA_DIR}/decks.py ${NISDATA_DIR}/endf.py ${NISDATA_DIR}/fetch.py
    ${NISDATA_DIR}/levels.py ${NISDATA_DIR}/libraries.py ${NISDATA_DIR}/locks.py ${NISDATA_DIR}/mt5.py
    ${NISDATA_DIR}/pipeline.py ${NISDATA_DIR}/runner.py ${NISDATA_DIR}/ui.py ${NISDATA_DIR}/ukaea1102.txt)

# the CMake build: the package in the build folder (PYTHONPATH=build/bin/python3)
add_custom_command(TARGET ${NIS_PY_NAME} POST_BUILD
    COMMAND ${CMAKE_COMMAND} -E make_directory ${PY_OUTPUT_DIR}/nispy/_nisdata
    COMMAND ${CMAKE_COMMAND} -E copy_if_different ${NISPY_FILES} ${PY_OUTPUT_DIR}/nispy
    COMMAND ${CMAKE_COMMAND} -E copy_if_different ${NISPY_NISDATA_FILES} ${PY_OUTPUT_DIR}/nispy/_nisdata)

# a pip or uv build (scikit-build-core): the package in the wheel
if(SKBUILD)
    install(TARGETS ${NIS_PY_NAME} LIBRARY DESTINATION nispy)
    install(FILES ${NISPY_FILES} DESTINATION nispy)
    install(FILES ${NISPY_NISDATA_FILES} DESTINATION nispy/_nisdata)
endif()
