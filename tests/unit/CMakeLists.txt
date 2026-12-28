include(FindOrFetchCatch2)
include(Catch)

##########################
# OBJECT library: Symbolic layer tests (SeQuant-symb)
##########################
set(symb_test_sources
    "test_abstract_tensor.cpp"
    "test_asy_cost.cpp"
    "test_binary_node.cpp"
    "test_bliss.cpp"
    "test_canonicalize.cpp"
    "test_expr.cpp"
    "test_format.cpp"
    "test_index.cpp"
    "test_iterator.cpp"
    "test_latex.cpp"
    "test_lexicographic_order.cpp"
    "test_macros.cpp"
    "test_math.cpp"
    "test_meta.cpp"
    "test_op.cpp"
    "test_parse.cpp"
    "test_runtime.cpp"
    "test_space.cpp"
    "test_tensor.cpp"
    "test_tensor_network.cpp"
    "test_utilities.cpp"
    "test_wick.cpp"
    "test_wick_extended.cpp"
)

add_library(unit_tests-sequant-symb-obj OBJECT ${symb_test_sources})
target_set_compiler_flags(unit_tests-sequant-symb-obj)
target_set_optimization_flags(unit_tests-sequant-symb-obj)
set_target_properties(unit_tests-sequant-symb-obj PROPERTIES CXX_SCAN_FOR_MODULES OFF)
# the standard registries (mbpt::make_sr_spaces and kin) live in SeQuant::mbpt,
# which most of these tests set up their Context with; a few also compare
# eval nodes
target_link_libraries(unit_tests-sequant-symb-obj
    PUBLIC SeQuant::symb SeQuant::bliss SeQuant::eval SeQuant::mbpt
    PRIVATE Catch2::Catch2 dtl::dtl)
target_compile_definitions(unit_tests-sequant-symb-obj PRIVATE
    SEQUANT_UNIT_TESTS_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")

##########################
# OBJECT library: Eval framework tests (SeQuant-eval)
##########################
set(eval_test_sources
    "test_eval_expr.cpp"
    "test_eval_node.cpp"
    "test_irreps.cpp"
    "test_basis.cpp"
    "test_lifetime_mask.cpp"
)
add_library(unit_tests-sequant-eval-obj OBJECT ${eval_test_sources})
target_set_compiler_flags(unit_tests-sequant-eval-obj)
target_set_optimization_flags(unit_tests-sequant-eval-obj)
set_target_properties(unit_tests-sequant-eval-obj PROPERTIES CXX_SCAN_FOR_MODULES OFF)
# SeQuant::mbpt for the standard registries and csv_transform
target_link_libraries(unit_tests-sequant-eval-obj
    PUBLIC SeQuant::eval SeQuant::mbpt
    PRIVATE Catch2::Catch2 dtl::dtl)
target_compile_definitions(unit_tests-sequant-eval-obj PRIVATE
    SEQUANT_UNIT_TESTS_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")

##########################
# OBJECT library: Optimize tests (SeQuant-optimize)
##########################
set(optimize_test_sources
    "test_extract_subtrees.cpp"
    "test_fusion.cpp"
    "test_name_recycling.cpp"
    "test_optimize.cpp"
)
add_library(unit_tests-sequant-optimize-obj OBJECT ${optimize_test_sources})
target_set_compiler_flags(unit_tests-sequant-optimize-obj)
target_set_optimization_flags(unit_tests-sequant-optimize-obj)
set_target_properties(unit_tests-sequant-optimize-obj PROPERTIES CXX_SCAN_FOR_MODULES OFF)
# SeQuant::mbpt for the standard registries and the AO/PAO/DF bases
target_link_libraries(unit_tests-sequant-optimize-obj
    PUBLIC SeQuant::optimize SeQuant::bliss SeQuant::mbpt
    PRIVATE Catch2::Catch2 dtl::dtl)
target_compile_definitions(unit_tests-sequant-optimize-obj PRIVATE
    SEQUANT_UNIT_TESTS_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")

##########################
# OBJECT library: Export tests (SeQuant-export)
##########################
set(export_test_sources
    "test_export.cpp"
    "test_export.hpp"
    "test_export_python.cpp"
)
add_library(unit_tests-sequant-export-obj OBJECT ${export_test_sources})
target_set_compiler_flags(unit_tests-sequant-export-obj)
target_set_optimization_flags(unit_tests-sequant-export-obj)
set_target_properties(unit_tests-sequant-export-obj PROPERTIES CXX_SCAN_FOR_MODULES OFF)
target_link_libraries(unit_tests-sequant-export-obj
    PUBLIC SeQuant::export SeQuant::optimize
    PRIVATE Catch2::Catch2 dtl::dtl Eigen3::Eigen)
target_compile_definitions(unit_tests-sequant-export-obj PRIVATE
    SEQUANT_UNIT_TESTS_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")

##########################
# OBJECT library: MBPT tests
##########################
set(mbpt_test_sources
    "csv_test_utils.hpp"
    "test_basis_wick.cpp"
    "test_biorthogonalization.cpp"
    "test_csv_mbpt.cpp"
    "test_csv_rules.cpp"
    "test_mbpt.cpp"
    "test_mbpt_cc.cpp"
    "test_pao_basis.cpp"
    "test_spin.cpp"
)

add_library(unit_tests-sequant-mbpt-obj OBJECT ${mbpt_test_sources})
target_set_compiler_flags(unit_tests-sequant-mbpt-obj)
target_set_optimization_flags(unit_tests-sequant-mbpt-obj)
set_target_properties(unit_tests-sequant-mbpt-obj PROPERTIES CXX_SCAN_FOR_MODULES OFF)
target_link_libraries(unit_tests-sequant-mbpt-obj
    PUBLIC SeQuant::mbpt
    PRIVATE Catch2::Catch2 dtl::dtl)
target_compile_definitions(unit_tests-sequant-mbpt-obj PRIVATE
    SEQUANT_UNIT_TESTS_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")

##########################
# OBJECT library: Symbolic differentiation tests (SeQuant/core/deriv and the
# mbpt generators of the functions it differentiates)
##########################
set(deriv_test_sources
    "deriv/contexts.cpp"
    "deriv/evaluator.cpp"
    "deriv/hf_model.cpp"
    "deriv/identities.cpp"
    "deriv/numerical_check.cpp"
    "deriv/test_deriv_hf.cpp"
    "deriv/test_deriv_hf_numeric.cpp"
    "deriv/test_deriv_identities.cpp"
    "deriv/test_deriv_numerical_check.cpp"
    "deriv/test_deriv_rules.cpp"
    "deriv/test_deriv_taylor_series.cpp"
)
add_library(unit_tests-sequant-deriv-obj OBJECT ${deriv_test_sources})
target_set_compiler_flags(unit_tests-sequant-deriv-obj)
target_set_optimization_flags(unit_tests-sequant-deriv-obj)
set_target_properties(unit_tests-sequant-deriv-obj PROPERTIES CXX_SCAN_FOR_MODULES OFF)
# Eigen: deriv/hf_model.cpp
target_link_libraries(unit_tests-sequant-deriv-obj
    PUBLIC SeQuant::mbpt
    PRIVATE Catch2::Catch2 dtl::dtl Eigen3::Eigen)
# catch2_sequant.hpp
target_include_directories(unit_tests-sequant-deriv-obj PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}")
target_compile_definitions(unit_tests-sequant-deriv-obj PRIVATE
    SEQUANT_UNIT_TESTS_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")

##########################
# OBJECT library: TiledArray backend tests (conditional)
##########################
if (SEQUANT_HAS_TILEDARRAY)
    # test_eval_ta*.cpp are separate translation units, each kept out of the
    # unity build: all of them in one (or in a unity batch) need more compiler
    # memory than a CI runner has
    set(eval_ta_test_sources
        "test_eval_ta.cpp"
        "test_eval_ta_batched_external.cpp"
        "test_eval_ta_evaluators.cpp"
        "test_eval_ta_lazy_views.cpp"
        "test_eval_ta_ordered.cpp"
        "test_eval_ta_shapes.cpp"
        "test_cache_manager.cpp"
    )
    add_library(unit_tests-sequant-eval-ta-obj OBJECT ${eval_ta_test_sources})
    target_set_compiler_flags(unit_tests-sequant-eval-ta-obj)
    target_set_optimization_flags(unit_tests-sequant-eval-ta-obj)
    sequant_heavy_compile(unit_tests-sequant-eval-ta-obj)
    set_target_properties(unit_tests-sequant-eval-ta-obj PROPERTIES CXX_SCAN_FOR_MODULES OFF)
    target_link_libraries(unit_tests-sequant-eval-ta-obj
        PUBLIC SeQuant::eval::ta SeQuant::mbpt
        PRIVATE Catch2::Catch2 dtl::dtl)
    target_compile_definitions(unit_tests-sequant-eval-ta-obj PRIVATE
        SEQUANT_UNIT_TESTS_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")
    set_source_files_properties(${eval_ta_test_sources}
        PROPERTIES SKIP_UNITY_BUILD_INCLUSION ON)
    # the water STO-3G integrals of the eval integration test, read with its
    # own reader (data_info, eval_utils.hpp)
    set(eval_data_dir "${CMAKE_CURRENT_SOURCE_DIR}/../integration/eval")
    target_sources(unit_tests-sequant-eval-ta-obj PRIVATE
        "${eval_data_dir}/data_info.cpp")
    target_include_directories(unit_tests-sequant-eval-ta-obj PRIVATE
        "${eval_data_dir}")
    target_compile_definitions(unit_tests-sequant-eval-ta-obj PRIVATE
        SEQUANT_EVAL_DATA_DIR="${eval_data_dir}")
endif()

##########################
# OBJECT library: BTAS backend tests (conditional)
##########################
if (SEQUANT_HAS_BTAS)
    set(eval_btas_test_sources "test_eval_btas.cpp")
    # Include cache_manager test if TA is not available (avoid duplicate)
    if (NOT SEQUANT_HAS_TILEDARRAY)
        list(APPEND eval_btas_test_sources "test_cache_manager.cpp")
    endif()
    add_library(unit_tests-sequant-eval-btas-obj OBJECT ${eval_btas_test_sources})
    target_set_compiler_flags(unit_tests-sequant-eval-btas-obj)
    target_set_optimization_flags(unit_tests-sequant-eval-btas-obj)
    set_target_properties(unit_tests-sequant-eval-btas-obj PROPERTIES CXX_SCAN_FOR_MODULES OFF)
    target_link_libraries(unit_tests-sequant-eval-btas-obj
        PUBLIC SeQuant::eval::btas SeQuant::mbpt
        PRIVATE Catch2::Catch2 dtl::dtl)
    target_compile_definitions(unit_tests-sequant-eval-btas-obj PRIVATE
        SEQUANT_UNIT_TESTS_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")
    set_source_files_properties(${eval_btas_test_sources}
        PROPERTIES SKIP_UNITY_BUILD_INCLUSION ON)
endif()

##########################
# OBJECT library: TAPP backend tests (conditional)
##########################
if (SEQUANT_HAS_TAPP)
    set(eval_tapp_test_sources "test_eval_tapp.cpp")
    add_library(unit_tests-sequant-eval-tapp-obj OBJECT ${eval_tapp_test_sources})
    target_set_compiler_flags(unit_tests-sequant-eval-tapp-obj)
    target_set_optimization_flags(unit_tests-sequant-eval-tapp-obj)
    set_target_properties(unit_tests-sequant-eval-tapp-obj PROPERTIES CXX_SCAN_FOR_MODULES OFF)
    target_link_libraries(unit_tests-sequant-eval-tapp-obj
        PUBLIC SeQuant::eval::tapp SeQuant::mbpt
        PRIVATE Catch2::Catch2 dtl::dtl)
    target_compile_definitions(unit_tests-sequant-eval-tapp-obj PRIVATE
        SEQUANT_UNIT_TESTS_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")
    set_source_files_properties(${eval_tapp_test_sources}
        PROPERTIES SKIP_UNITY_BUILD_INCLUSION ON)
endif()

##########################
# OBJECT library: DryRun backend tests
##########################
set(eval_dryrun_test_sources
    "test_cell_registry.cpp"
    "test_cell_table.cpp"
    "test_dag_dot_dump.cpp"
    "test_dag_scope.cpp"
    "test_eval_dryrun.cpp"
    "test_eval_ordered.cpp"
    "test_legality.cpp"
    "test_ordered_executor.cpp"
    "test_ordered_random.cpp"
    "test_ordered_schedule.cpp"
    "test_peak_profile.cpp"
    "test_schedule_document.cpp"
    "test_slicing_signature.cpp"
)
add_library(unit_tests-sequant-eval-dryrun-obj OBJECT ${eval_dryrun_test_sources})
target_set_compiler_flags(unit_tests-sequant-eval-dryrun-obj)
target_set_optimization_flags(unit_tests-sequant-eval-dryrun-obj)
sequant_heavy_compile(unit_tests-sequant-eval-dryrun-obj)
set_target_properties(unit_tests-sequant-eval-dryrun-obj PROPERTIES CXX_SCAN_FOR_MODULES OFF)
target_link_libraries(unit_tests-sequant-eval-dryrun-obj
    PUBLIC SeQuant::eval SeQuant::optimize SeQuant::bliss SeQuant::mbpt
    PRIVATE Catch2::Catch2 dtl::dtl)
# test_eval_ordered.cpp duplicates test_ordered_executor.cpp's own minimal
# ScalarEvalExpr/ScalarLeafEvaluator/scalar_tree fixture inside an anonymous
# namespace (that file's own established precedent: no shared test header
# exists between the two, see both files' own top-of-file comments). Under a
# Unity build every listed .cpp is concatenated into ONE translation unit, so
# anonymous-namespace uniqueness (normally per-TU) stops distinguishing the
# two files' identically-named symbols and they collide. Give this file its
# own TU.
set_source_files_properties("test_eval_ordered.cpp"
    PROPERTIES SKIP_UNITY_BUILD_INCLUSION ON)
# test_ordered_executor.cpp (~5.4 kLOC) and test_ordered_schedule.cpp (~3.2
# kLOC) are by far the largest sources here and both instantiate deep
# Catch2 + eval template stacks. Concatenated into one Unity translation unit
# they make a single cc1plus invocation whose peak memory exceeds what a
# 16 GB 2-core CI runner can afford next to a second parallel compile (the
# GitHub ubuntu-24.04 Debug + CMAKE_UNITY_BUILD job was killed mid-compile of
# this target's unity_0). Give each its own TU. test_eval_dryrun.cpp
# (~5.2 kLOC) is as large and gets its own TU for the same reason: the
# same job was killed again once it grew. The remaining sources still share
# a TU.
set_source_files_properties("test_ordered_executor.cpp" "test_ordered_schedule.cpp"
    "test_eval_dryrun.cpp"
    PROPERTIES SKIP_UNITY_BUILD_INCLUSION ON)
target_compile_definitions(unit_tests-sequant-eval-dryrun-obj PRIVATE
    SEQUANT_UNIT_TESTS_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")

# range-v3 headers name their ::meta namespace unqualified, which is ambiguous
# with sequant::meta once a file-scope `using namespace sequant` is in effect.
# Under a Unity build such a directive leaks into the files concatenated after
# it, so a range-v3 header first parsed there fails to compile. Parse them all
# ahead of every file instead (include guards make this free after the first).
foreach(_module IN ITEMS symb eval optimize export mbpt deriv eval-dryrun eval-ta eval-btas eval-tapp)
    if (TARGET unit_tests-sequant-${_module}-obj)
        set_property(TARGET unit_tests-sequant-${_module}-obj PROPERTY
            UNITY_BUILD_CODE_BEFORE_INCLUDE "#include <range/v3/all.hpp>")
    endif()
endforeach()

##########################
# Single executable combining all OBJECT libraries
# NB linking OBJECT libraries (since CMake 3.21) both includes their object
# files AND propagates their PUBLIC/INTERFACE usage requirements, so the
# SeQuant module link deps flow through automatically.
##########################
add_executable(unit_tests-sequant ${BUILD_BY_DEFAULT}
    "test_main.cpp"
)
set_target_properties(unit_tests-sequant PROPERTIES CXX_SCAN_FOR_MODULES OFF)
target_link_libraries(unit_tests-sequant PRIVATE
    unit_tests-sequant-symb-obj
    unit_tests-sequant-eval-obj
    unit_tests-sequant-optimize-obj
    unit_tests-sequant-export-obj
    unit_tests-sequant-mbpt-obj
    unit_tests-sequant-deriv-obj
    unit_tests-sequant-eval-dryrun-obj
    Catch2::Catch2
    dtl::dtl)
if (SEQUANT_HAS_TILEDARRAY)
    target_link_libraries(unit_tests-sequant PRIVATE unit_tests-sequant-eval-ta-obj)
endif()
if (SEQUANT_HAS_BTAS)
    target_link_libraries(unit_tests-sequant PRIVATE unit_tests-sequant-eval-btas-obj)
endif()
if (SEQUANT_HAS_TAPP)
    target_link_libraries(unit_tests-sequant PRIVATE unit_tests-sequant-eval-tapp-obj)
endif()

target_compile_definitions(unit_tests-sequant PRIVATE
    SEQUANT_UNIT_TESTS_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")

# Skip unity build for test_main.cpp
set_source_files_properties("test_main.cpp"
    PROPERTIES SKIP_UNITY_BUILD_INCLUSION ON)

# Optional: Find Python for PythonEinsumGenerator validation tests
find_package(Python 3 COMPONENTS Interpreter QUIET)
if(Python_Interpreter_FOUND)
    message(STATUS "Found Python: ${Python_EXECUTABLE} (version ${Python_VERSION}) for export validation tests")

    # Check for NumPy
    execute_process(
        COMMAND "${Python_EXECUTABLE}" "-c" "import numpy; print(numpy.__version__)"
        RESULT_VARIABLE _numpy_status
        OUTPUT_VARIABLE _numpy_version
        ERROR_QUIET
        OUTPUT_STRIP_TRAILING_WHITESPACE
    )

    if(_numpy_status EQUAL 0)
        message(STATUS "NumPy ${_numpy_version} found for export validation tests")
        target_compile_definitions(unit_tests-sequant-export-obj PRIVATE
            SEQUANT_HAS_NUMPY_FOR_VALIDATION=1)
    else()
        message(STATUS "NumPy not found - PythonEinsumGenerator NumPy validation tests will be disabled")
    endif()

    # Check for PyTorch
    execute_process(
        COMMAND "${Python_EXECUTABLE}" "-c" "import torch; print(torch.__version__)"
        RESULT_VARIABLE _torch_status
        OUTPUT_VARIABLE _torch_version
        ERROR_QUIET
        OUTPUT_STRIP_TRAILING_WHITESPACE
    )

    if(_torch_status EQUAL 0)
        message(STATUS "PyTorch ${_torch_version} found for export validation tests")
        target_compile_definitions(unit_tests-sequant-export-obj PRIVATE
            SEQUANT_HAS_TORCH_FOR_VALIDATION=1)
    else()
        message(STATUS "PyTorch not found - PythonEinsumGenerator PyTorch validation tests will be disabled")
    endif()

    if (_numpy_status EQUAL 0 OR _torch_status EQUAL 0)
        target_compile_definitions(unit_tests-sequant-export-obj PRIVATE
            SEQUANT_UNITTESTS_PYTHON_EXECUTABLE="${Python_EXECUTABLE}")
    endif()
else()
    message(STATUS "Python not found - PythonEinsumGenerator validation tests will be disabled")
endif()

# Long cases in these objects (e.g. the water-20-sized eval fixtures) take
# minutes each under ASan/UBSan, valgrind and MSVC's Debug STL; they are skipped
# when SEQUANT_SKIP_LONG_TESTS is ON and in every Debug configuration. Those of
# deriv then run a part of their checks: the identities still cover every CC
# variant, some on a reduced part (cc_variants() in deriv/identities.hpp).
foreach(obj IN ITEMS symb mbpt deriv eval-dryrun eval-ta)
    if (TARGET unit_tests-sequant-${obj}-obj)
        target_compile_definitions(unit_tests-sequant-${obj}-obj PRIVATE
            $<${SEQUANT_SKIP_LONG_TESTS_GENEX}:SEQUANT_SKIP_LONG_TESTS=1>)
    endif()
endforeach()

target_set_compiler_flags(unit_tests-sequant)
target_set_optimization_flags(unit_tests-sequant)

if (SEQUANT_TESTS)
    catch_discover_tests(
        unit_tests-sequant
        TEST_PREFIX "sequant/unit/"
        WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}"
        PROPERTIES FIXTURES_REQUIRED "SEQUANT_BUILD_ALL"
    )
else()
    add_test(
        NAME "sequant/unit"
        COMMAND unit_tests-sequant
        WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}"
    )

    set(TEST_NAMES "sequant/unit")
    build_test_as_needed(unit_tests-sequant "sequant/unit" TEST_NAMES)
endif()
