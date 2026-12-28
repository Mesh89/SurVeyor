cmake_minimum_required(VERSION 3.5)
project(SurVeyor)

set(CMAKE_CXX_STANDARD 11)
if (NATIVE)
    set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -march=native")
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -march=native")
    message("Building with -march=native")
endif()
set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} -pthread")

add_definitions(-DCMAKE_EXPORT_COMPILE_COMMANDS=ON)
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin)

if (APPLE AND NOT CMAKE_OSX_ARCHITECTURES)
    set(CMAKE_OSX_ARCHITECTURES "x86_64")
endif()

set(HTSLIB_DIR "${CMAKE_CURRENT_SOURCE_DIR}/htslib-1.24")
include_directories("${HTSLIB_DIR}")
include_directories("${HTSLIB_DIR}/include")

# C and C++ target flags must agree; selection lives in the SSW adapter files.
set(SSW_SOURCES libs/ssw_selected.c libs/ssw_selected.cpp)

# src
add_executable(reads_categorizer src/reads_categorizer.cpp)
add_executable(clip_consensus_builder ${SSW_SOURCES} src/clip_consensus_builder.cpp)
add_executable(find_svs_from_sr_consensuses ${SSW_SOURCES} src/find_svs_from_sr_consensuses.cpp)
add_executable(merge_compatible_haplotypes src/merge_compatible_haplotypes.cpp)
add_executable(dp_clusterer ${SSW_SOURCES} src/dp_clusterer.cpp)
add_executable(insertions_assembler ${SSW_SOURCES} src/insertions_assembler.cpp)
add_executable(concat_vcf src/concat_vcf.cpp)
add_executable(genotype ${SSW_SOURCES} src/genotype.cpp src/hp_dosage.cpp)
add_executable(generate_read_evidence ${SSW_SOURCES} src/generate_read_evidence.cpp)
add_executable(reconcile_vcf_gt src/reconcile_vcf_gt.cpp)
add_executable(write_aux_snps src/write_aux_snps.cpp)
add_executable(extract_features src/extract_features.cpp)
add_executable(write_classifier_vcf src/write_classifier_vcf.cpp)
add_executable(resolve_incompatible_gts src/resolve_incompatible_gts.cpp)
add_executable(find_hp_indels ${SSW_SOURCES} src/find_hp_indels.cpp)

# utils
add_executable(compare ${SSW_SOURCES} utils/compare.cpp)
add_executable(normalise ${SSW_SOURCES} utils/normalise.cpp)
add_executable(cluster ${SSW_SOURCES} utils/cluster.cpp)
add_executable(insertions_to_duplications ${SSW_SOURCES} utils/insertions_to_duplications.cpp)
add_executable(check_duplicate_ids utils/check_duplicate_ids.cpp)
add_executable(dedup_vcf utils/dedup_vcf.cpp)
add_executable(split_ins_to_dup utils/split_ins_to_dup.cpp)
add_executable(expand_aux_haplotypes src/expand_aux_haplotypes.cpp)

# benchmark
add_executable(set_gt benchmark/set_gt.cpp)

# Refresh cached paths when upgrading the bundled HTSlib.
unset(HTS_LIB CACHE)
find_library(HTS_LIB hts PATHS "${HTSLIB_DIR}/lib" NO_DEFAULT_PATH)
if (NOT HTS_LIB)
    message(FATAL_ERROR "HTSlib 1.24 is not built. Run ./build_htslib.sh first.")
endif()

# src
target_link_libraries(reads_categorizer "${HTS_LIB}")
target_link_libraries(clip_consensus_builder "${HTS_LIB}")
target_link_libraries(find_svs_from_sr_consensuses "${HTS_LIB}")
target_link_libraries(merge_compatible_haplotypes "${HTS_LIB}")
target_link_libraries(dp_clusterer "${HTS_LIB}")
target_link_libraries(insertions_assembler "${HTS_LIB}")
target_link_libraries(concat_vcf "${HTS_LIB}")
target_link_libraries(genotype "${HTS_LIB}")
target_link_libraries(generate_read_evidence "${HTS_LIB}")
target_link_libraries(reconcile_vcf_gt "${HTS_LIB}")
target_link_libraries(write_aux_snps "${HTS_LIB}")
target_link_libraries(extract_features "${HTS_LIB}")
target_link_libraries(write_classifier_vcf "${HTS_LIB}")
target_link_libraries(resolve_incompatible_gts "${HTS_LIB}")
target_link_libraries(find_hp_indels "${HTS_LIB}")

# utils
target_link_libraries(compare "${HTS_LIB}")
target_link_libraries(normalise "${HTS_LIB}")
target_link_libraries(cluster "${HTS_LIB}")
target_link_libraries(insertions_to_duplications "${HTS_LIB}")
target_link_libraries(check_duplicate_ids "${HTS_LIB}")
target_link_libraries(dedup_vcf "${HTS_LIB}")
target_link_libraries(split_ins_to_dup "${HTS_LIB}")
target_link_libraries(expand_aux_haplotypes "${HTS_LIB}")

# benchmark
target_link_libraries(set_gt "${HTS_LIB}")
