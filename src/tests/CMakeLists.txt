set(CPP_UNIT_TESTS_NAME nistests)

set(CPP_UNIT_TESTS_SOURCES
  test_cram_accuracy.cpp
  test_cram_adjoint.cpp
  test_gradient.cpp
  test_decayheat.cpp
  test_maths.cpp
  test_solver.cpp
  test_spectrum.cpp
  test_steps.cpp
  test_util.cpp
  test_abundances.cpp
  test_zai.cpp
  test_physics.cpp
  test_validate.cpp
  test_steps_gradient.cpp
  data/test_decay_products.cpp
  data/test_fission_yields_data.cpp
  data/test_reaction_internal.cpp
  data/test_reaction_gradient.cpp
  data/test_decay_data.cpp
  data/test_reaction_data.cpp
  endf/test_decay.cpp
  endf/test_fission_yields.cpp
  endf/test_reaction.cpp
  endf/test_endf_tapes.cpp
  io/test_benchmark_decks.cpp
  io/test_helpers.cpp
  io/test_input.cpp
  io/test_json_validate.cpp
  io/test_input_output.cpp
  io/test_json.cpp
  test_reference_equivalence.cpp
  test_integration_mini.cpp
  test_uncertainty.cpp
  uncertainty/test_linear.cpp
)

add_executable(${CPP_UNIT_TESTS_NAME} ${CPP_UNIT_TESTS_SOURCES})

# the FNS decks in benchmarks/fns are read by a test
target_compile_definitions(${CPP_UNIT_TESTS_NAME} PRIVATE NIS_BENCHMARKS_DIR="${CMAKE_SOURCE_DIR}/benchmarks")
# the small nuclear data of the integration tests (made by scripts/make_test_data.py)
target_compile_definitions(${CPP_UNIT_TESTS_NAME} PRIVATE NIS_TEST_RESOURCES_DIR="${CMAKE_CURRENT_SOURCE_DIR}/resources")

target_link_libraries(${CPP_UNIT_TESTS_NAME}
  PRIVATE
    Catch2::Catch2WithMain
    ${NIS_LIB_NAME}
)

# Set the exe properties
set_target_properties(${CPP_UNIT_TESTS_NAME}
                      PROPERTIES OUTPUT_NAME ${CPP_UNIT_TESTS_NAME}
                      VERSION ${NIS_PROJECT_VERSION}
                      RUNTIME_OUTPUT_DIRECTORY ${NIS_BUILD_DIR}/bin)
