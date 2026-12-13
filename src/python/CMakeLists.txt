set (NIS_PY_NAME _pynis)

set(PY_API_SOURCES
    # ${NIS_CPP_SOURCES}
    pynis.cpp
)

pybind11_add_module(${NIS_PY_NAME} MODULE ${PY_API_SOURCES})

if(APPLE)
    set ( CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -undefined dynamic_lookup")
endif()

link_directories (${NIS_BUILD_DIR}/lib)
target_link_libraries(${NIS_PY_NAME} PRIVATE pybind11::module ${NIS_LIB_NAME})

set_target_properties(${NIS_PY_NAME}
                      PROPERTIES OUTPUT_NAME ${NIS_PY_NAME}
                      POSITION_INDEPENDENT_CODE TRUE
                      LIBRARY_OUTPUT_DIRECTORY ${PY_OUTPUT_DIR}/pynis
                      ARCHIVE_OUTPUT_DIRECTORY ${PY_OUTPUT_DIR}/pynis
                      RUNTIME_OUTPUT_DIRECTORY ${PY_OUTPUT_DIR}/pynis
                      CXX_VISIBILITY_PRESET "hidden"
                      CUDA_VISIBILITY_PRESET "hidden")

# link time optimisation, not on Windows: clang-cl needs lld for it
if(NOT MSVC)
    set_target_properties(${NIS_PY_NAME} PROPERTIES INTERPROCEDURAL_OPTIMIZATION ON)
endif()

# The package pynis: the compiled module _pynis, the Python files of src/python/pynis, and in pynis/_nisdata
# the download code of processing/nisdata (one copy of the code, in processing/nisdata)
set(PYNIS_FILES ${CMAKE_CURRENT_SOURCE_DIR}/pynis/__init__.py ${CMAKE_CURRENT_SOURCE_DIR}/pynis/_data.py)
set(NISDATA_DIR ${CMAKE_SOURCE_DIR}/processing/nisdata)
set(PYNIS_NISDATA_FILES ${CMAKE_CURRENT_SOURCE_DIR}/pynis/_nisdata/__init__.py
    ${NISDATA_DIR}/endf.py ${NISDATA_DIR}/fetch.py ${NISDATA_DIR}/libraries.py)

# the CMake build: the package in the build folder (PYTHONPATH=build/bin/python3)
add_custom_command(TARGET ${NIS_PY_NAME} POST_BUILD
    COMMAND ${CMAKE_COMMAND} -E make_directory ${PY_OUTPUT_DIR}/pynis/_nisdata
    COMMAND ${CMAKE_COMMAND} -E copy_if_different ${PYNIS_FILES} ${PY_OUTPUT_DIR}/pynis
    COMMAND ${CMAKE_COMMAND} -E copy_if_different ${PYNIS_NISDATA_FILES} ${PY_OUTPUT_DIR}/pynis/_nisdata)

# a pip or uv build (scikit-build-core): the package in the wheel
if(SKBUILD)
    install(TARGETS ${NIS_PY_NAME} LIBRARY DESTINATION pynis)
    install(FILES ${PYNIS_FILES} DESTINATION pynis)
    install(FILES ${PYNIS_NISDATA_FILES} DESTINATION pynis/_nisdata)
endif()
