########################################################################
# CMake build script for DRet Library.

cmake_minimum_required(VERSION 3.10)

option(dret_build_tests "Build all of drl's tests." ON)
option(dret_build_tools "Build all of drl's tools." ON)
option(dret_build_benchmarks "Build all of drl's benchmarks." ON)

set(DRET_DEFAULT_ALPHABET_WIDTH 8 CACHE STRING "Default alphabet width for the ${PROJECT_NAME} project.")


#Project Information
project(dret
        VERSION 0.0.0
        LANGUAGES CXX)


# Location of internal cmake modules
set(CMAKE_MODULE_PATH
        ${CMAKE_MODULE_PATH}
        ${PROJECT_SOURCE_DIR}/cmake)

# Guard against in-source builds and bad build-type strings
include(ConfigSafeGuards)


#Global Setup
set(CMAKE_CXX_STANDARD 20)


#Global C++ Flags
set(CMAKE_CXX_FLAGS_DEBUG "-O0 -ggdb -g")
set(CMAKE_CXX_FLAGS_RELEASE "-Ofast -fstrict-aliasing -DNDEBUG -march=native")
set(CMAKE_CXX_FLAGS_RELWITHDEBINFO "-g -ggdb -Ofast -fstrict-aliasing -march=native")


# Set common include folder for module
set(COMMON_INCLUDES
        ${PROJECT_SOURCE_DIR}/include
        ${CMAKE_INSTALL_PREFIX}/include
        ${CMAKE_PREFIX_PATH}/include)

include_directories(${COMMON_INCLUDES})


set(SOURCE_FILES
        # Root: project config + foundational base classes used by every family.
        ${PROJECT_SOURCE_DIR}/include/dret/config.h
        ${PROJECT_SOURCE_DIR}/include/dret/index_base.h
        ${PROJECT_SOURCE_DIR}/include/dret/archive.h
        ${PROJECT_SOURCE_DIR}/include/dret/fields.h
        ${PROJECT_SOURCE_DIR}/include/dret/construct_base.h
        ${PROJECT_SOURCE_DIR}/include/dret/size_report.h
        ${PROJECT_SOURCE_DIR}/include/dret/collection.h
        ${PROJECT_SOURCE_DIR}/include/dret/sink.h

        # backend/: document-array backends, shared by every index that expands positions.
        ${PROJECT_SOURCE_DIR}/include/dret/backend/backend.h
        ${PROJECT_SOURCE_DIR}/include/dret/backend/da.h
        ${PROJECT_SOURCE_DIR}/include/dret/backend/grammar.h
        ${PROJECT_SOURCE_DIR}/include/dret/backend/sa_phi.h
        ${PROJECT_SOURCE_DIR}/include/dret/backend/rlcsa.h
        ${PROJECT_SOURCE_DIR}/include/dret/backend/wavelet_da.h
        ${PROJECT_SOURCE_DIR}/include/dret/backend/diff_sa.h
        ${PROJECT_SOURCE_DIR}/include/dret/backend/rlz_da.h

        # rlz/: the RLZ parse of the DA (the reference, the greedy parse, pruning).
        ${PROJECT_SOURCE_DIR}/include/dret/rlz/params.h
        ${PROJECT_SOURCE_DIR}/include/dret/rlz/parallel.h
        ${PROJECT_SOURCE_DIR}/include/dret/rlz/reference.h
        ${PROJECT_SOURCE_DIR}/include/dret/rlz/parse.h

        # common/: small cross-cutting utilities.
        ${PROJECT_SOURCE_DIR}/include/dret/common/algorithm.h
        ${PROJECT_SOURCE_DIR}/include/dret/common/util.h
        ${PROJECT_SOURCE_DIR}/include/dret/common/tf.h

        # slp/: SLP variants and helpers, and the builds of the DA's grammars.
        ${PROJECT_SOURCE_DIR}/include/dret/slp/da_grammar.h
        ${PROJECT_SOURCE_DIR}/include/dret/slp/gcda_grammar.h
        ${PROJECT_SOURCE_DIR}/include/dret/slp/separated_rp_lists.h
        ${PROJECT_SOURCE_DIR}/include/dret/slp/rule_expansion.h
        ${PROJECT_SOURCE_DIR}/include/dret/slp/bare_grammar.h
        ${PROJECT_SOURCE_DIR}/include/dret/slp/slp_components.h
        ${PROJECT_SOURCE_DIR}/include/dret/slp/slp_tools.h
        ${PROJECT_SOURCE_DIR}/include/dret/slp/basic_slp_span_length.h
        ${PROJECT_SOURCE_DIR}/include/dret/slp/differential_slp.h
        ${PROJECT_SOURCE_DIR}/include/dret/slp/differential_light_slp.h
        ${PROJECT_SOURCE_DIR}/include/dret/slp/combined_slp_with_unit_cover.h
        ${PROJECT_SOURCE_DIR}/include/dret/slp/compact_bp_slp.h
        ${PROJECT_SOURCE_DIR}/include/dret/slp/compact_louds_slp.h

        # rmq/: RMQ traversal schemes.
        ${PROJECT_SOURCE_DIR}/include/dret/rmq/doc_list_rmq_scheme.h

        # doc_freq/: document frequencies: the oracles and the cores that need one (the brute-force and
        # GCDA-with-counts ones are the listing cores with a frequency sink, dret/sink.h).
        ${PROJECT_SOURCE_DIR}/include/dret/doc_freq/frequencies.h
        ${PROJECT_SOURCE_DIR}/include/dret/doc_freq/gcda_counts.h
        ${PROJECT_SOURCE_DIR}/include/dret/doc_freq/oracle.h
        ${PROJECT_SOURCE_DIR}/include/dret/doc_freq/rmq_core.h
        ${PROJECT_SOURCE_DIR}/include/dret/doc_freq/gcda_occs_core.h

        # doc_list/: document-listing family — all listing index entry points.
        ${PROJECT_SOURCE_DIR}/include/dret/doc_list/doc_list_base.h
        ${PROJECT_SOURCE_DIR}/include/dret/doc_list/doc_index.h
        ${PROJECT_SOURCE_DIR}/include/dret/doc_list/list_sink.h
        ${PROJECT_SOURCE_DIR}/include/dret/doc_list/brute_core.h
        ${PROJECT_SOURCE_DIR}/include/dret/doc_list/sampled_tree_core.h
        ${PROJECT_SOURCE_DIR}/include/dret/doc_list/node_sets.h
        ${PROJECT_SOURCE_DIR}/include/dret/doc_list/doc_list_brute.h
        ${PROJECT_SOURCE_DIR}/include/dret/doc_list/doc_list_brute_backend.h
        ${PROJECT_SOURCE_DIR}/include/dret/doc_list/doc_list_rmq.h
        ${PROJECT_SOURCE_DIR}/include/dret/doc_list/doc_list_slp.h
        ${PROJECT_SOURCE_DIR}/include/dret/doc_list/doc_list_gcda.h
        ${PROJECT_SOURCE_DIR}/include/dret/doc_list/doc_list_gcda_backend.h
        ${PROJECT_SOURCE_DIR}/include/dret/doc_list/doc_list_pdl.h

        # pdl/: PDL infrastructure (codecs + sparse tree + storage policy).
        ${PROJECT_SOURCE_DIR}/include/dret/pdl/storage_policy.h
        ${PROJECT_SOURCE_DIR}/include/dret/pdl/tree_core.h
        ${PROJECT_SOURCE_DIR}/include/dret/pdl/tree_builder.h
        ${PROJECT_SOURCE_DIR}/include/dret/pdl/build_pdl_core.h
        ${PROJECT_SOURCE_DIR}/include/dret/pdl/set_codecs.h
)

add_library(dret INTERFACE)
target_sources(dret INTERFACE ${SOURCE_FILES})
target_include_directories(dret INTERFACE ${PROJECT_SOURCE_DIR}/include/dret)

add_compile_definitions(DRET_DEFAULT_ALPHABET_WIDTH=${DRET_DEFAULT_ALPHABET_WIDTH})

include(internal_utils)

include(ConfigSDSL)
include(ConfigGrammar)
# dret links nlohmann_json itself, so it declares it too: don't rely on sr-index's declaration.
include(ConfigNJSON)
include(ConfigSRIndex)
include(ConfigRLCSA)
find_package(OpenMP REQUIRED)
set(LIBS ${SDSL_LIB} grammar sr-index nlohmann_json::nlohmann_json rlcsa ${OpenMP_CXX_LIBRARIES})
target_link_libraries(dret INTERFACE ${LIBS})

include(ConfigRePair)
# Both of RePair's balanced builds are available; RunRePair picks one per document
# array from its element count. They differ only in the width of a sequence
# position -- `int` in upstream's `bal/`, `long long` in its `large/bal/` -- so
# they are named for that here. See include/dret/repair.h.
set(REPAIR_EXE_BAL32 "\"${${ExternalProjectName}_SOURCE_DIR}/bal/irepair\"")
set(REPAIR_EXE_BAL64 "\"${${ExternalProjectName}_SOURCE_DIR}/large/bal/irepair\"")
target_compile_definitions(dret INTERFACE REPAIR_EXE_BAL32=${REPAIR_EXE_BAL32})
target_compile_definitions(dret INTERFACE REPAIR_EXE_BAL64=${REPAIR_EXE_BAL64})

include(ConfigDSExtract)
set(VNMEXTRACT_EXE "\"${${ExternalProjectName}_VNMEXTRACT}\"")
target_compile_definitions(dret INTERFACE VNMEXTRACT_EXE=${VNMEXTRACT_EXE})


include(ConfigGFlags)

if (dret_build_tests)
    enable_testing()

    list(APPEND test_LIBS dret ${LIBS})

    include(ConfigGTest)
    list(APPEND test_LIBS gtest gtest_main gmock)

    cxx_test_with_flags_and_args(tf_test "" "${test_LIBS}" "" ${PROJECT_SOURCE_DIR}/test/tf_test.cpp)
    cxx_test_with_flags_and_args(algorithm_test "" "${test_LIBS}" "" ${PROJECT_SOURCE_DIR}/test/algorithm_test.cpp)
    cxx_test_with_flags_and_args(doc_list_test "" "${test_LIBS}" "" ${PROJECT_SOURCE_DIR}/test/doc_list_test.cpp)
    cxx_test_with_flags_and_args(doc_list_rmq_scheme_test "" "${test_LIBS}" "" ${PROJECT_SOURCE_DIR}/test/doc_list_rmq_scheme_test.cpp)
    cxx_test_with_flags_and_args(cilcp_fanout_test "" "${test_LIBS}" "" ${PROJECT_SOURCE_DIR}/test/cilcp_fanout_test.cpp)
    cxx_test_with_flags_and_args(cilcp_random_diff_test "" "${test_LIBS}" "" ${PROJECT_SOURCE_DIR}/test/cilcp_random_diff_test.cpp)
    # Standalone (its own main, no gtest): links only dret, for the sdsl headers.
    cxx_test_with_flags(cmr20_traversal_diff_test "" "dret" ${PROJECT_SOURCE_DIR}/test/cmr20_traversal_diff_test.cpp)
    cxx_test_with_flags_and_args(pdl_tree_builder_test "" "${test_LIBS}" "" ${PROJECT_SOURCE_DIR}/test/pdl_tree_builder_test.cpp)
    cxx_test_with_flags_and_args(pdl_tree_core_test "" "${test_LIBS}" "" ${PROJECT_SOURCE_DIR}/test/pdl_tree_core_test.cpp)
    cxx_test_with_flags_and_args(pdl_set_codecs_test "" "${test_LIBS}" "" ${PROJECT_SOURCE_DIR}/test/pdl_set_codecs_test.cpp)
    add_dependencies(pdl_set_codecs_test dsextract)
    cxx_test_with_flags_and_args(pdl_template_test "" "${test_LIBS}" "" ${PROJECT_SOURCE_DIR}/test/pdl_template_test.cpp)
    add_dependencies(pdl_template_test dsextract)
    cxx_test_with_flags_and_args(pdl_index_test "" "${test_LIBS}" "" ${PROJECT_SOURCE_DIR}/test/pdl_index_test.cpp)
    add_dependencies(pdl_index_test dsextract)
    cxx_test_with_flags_and_args(pdl_construct_load_test "" "${test_LIBS}" "" ${PROJECT_SOURCE_DIR}/test/pdl_construct_load_test.cpp)
    add_dependencies(pdl_construct_load_test dsextract)
    cxx_test_with_flags_and_args(pdl_search_test "" "${test_LIBS}" "" ${PROJECT_SOURCE_DIR}/test/pdl_search_test.cpp)
    add_dependencies(pdl_search_test dsextract)
    cxx_test_with_flags_and_args(pdl_tree_cover_test "" "${test_LIBS}" "" ${PROJECT_SOURCE_DIR}/test/pdl_tree_cover_test.cpp)
    cxx_test_with_flags_and_args(pdl_template_instantiation_test "" "${test_LIBS}" "" ${PROJECT_SOURCE_DIR}/test/pdl_template_instantiation_test.cpp)
    add_dependencies(pdl_template_instantiation_test dsextract)
    cxx_test_with_flags_and_args(pdl_get_docs_policy_test "" "${test_LIBS}" "" ${PROJECT_SOURCE_DIR}/test/pdl_get_docs_policy_test.cpp)
    cxx_test_with_flags_and_args(pdl_sample_dataset_parity_test "" "${test_LIBS}" "" ${PROJECT_SOURCE_DIR}/test/pdl_sample_dataset_parity_test.cpp)
    add_dependencies(pdl_sample_dataset_parity_test dsextract)
    cxx_test_with_flags_and_args(pdl_storage_policy_test "" "${test_LIBS}" "" ${PROJECT_SOURCE_DIR}/test/pdl_storage_policy_test.cpp)
    cxx_test_with_flags_and_args(pdl_cache_collision_test "" "${test_LIBS}" "" ${PROJECT_SOURCE_DIR}/test/pdl_cache_collision_test.cpp)
    cxx_test_with_flags_and_args(pdl_header_inclusion_test "" "${test_LIBS}" "" ${PROJECT_SOURCE_DIR}/test/pdl_header_inclusion_test.cpp)
    cxx_test_with_flags_and_args(repair_plan_test "" "${test_LIBS}" "" ${PROJECT_SOURCE_DIR}/test/repair_plan_test.cpp)
    cxx_test_with_flags_and_args(slp_expand_test "" "${test_LIBS}" "" ${PROJECT_SOURCE_DIR}/test/slp_expand_test.cpp)
    cxx_test_with_flags_and_args(separated_rp_lists_test "" "${test_LIBS}" "" ${PROJECT_SOURCE_DIR}/test/separated_rp_lists_test.cpp)
    cxx_test_with_flags_and_args(diff_slp_alphabet_test "" "${test_LIBS}" "" ${PROJECT_SOURCE_DIR}/test/diff_slp_alphabet_test.cpp)
    cxx_test_with_flags_and_args(stream_roundtrip_test "" "${test_LIBS}" "" ${PROJECT_SOURCE_DIR}/test/stream_roundtrip_test.cpp)
    cxx_test_with_flags_and_args(doc_freq_test "" "${test_LIBS}" "" ${PROJECT_SOURCE_DIR}/test/doc_freq_test.cpp)
    cxx_test_with_flags_and_args(reversed_view_test "" "${test_LIBS}" "" ${PROJECT_SOURCE_DIR}/test/reversed_view_test.cpp)
    cxx_test_with_flags_and_args(doc_freq_random_diff_test "" "${test_LIBS}" "" ${PROJECT_SOURCE_DIR}/test/doc_freq_random_diff_test.cpp)
    cxx_test_with_flags_and_args(rlz_da_test "" "${test_LIBS}" "" ${PROJECT_SOURCE_DIR}/test/rlz_da_test.cpp)
endif ()


find_package(Threads)

if (dret_build_tools)
    list(APPEND tool_LIBS dret ${LIBS} gflags::gflags)

    find_package(Threads)
    list(APPEND tool_LIBS ${CMAKE_THREAD_LIBS_INIT})

    cxx_executable_with_flags(dump_pdl_doclists "" "${tool_LIBS}" tool/dump_pdl_doclists.cpp)
endif ()


if (dret_build_benchmarks)
    add_subdirectory(benchmark)
endif ()
