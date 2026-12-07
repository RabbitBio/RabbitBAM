cmake_minimum_required(VERSION 3.13)
if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR AND NOT CMAKE_TOOLCHAIN_FILE)
    message(FATAL_ERROR "Use -DCMAKE_TOOLCHAIN_FILE=<sdk-prefix>/lib/cmake/SWBAM/SunwayToolchain.cmake")
endif()

project(SWBAMApp LANGUAGES C CXX)
set(CMAKE_CXX_STANDARD 11)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT TARGET swbam::swbam)
    find_package(SWBAM 0.1 CONFIG REQUIRED)
endif()
if(NOT TARGET swbam_benchmark_support)
    set(SWBAM_BENCHMARK_SUPPORT_DIR "${CMAKE_CURRENT_SOURCE_DIR}/../benchmark-support"
        CACHE PATH "Private RAM storage support directory")
    if(EXISTS "${SWBAM_BENCHMARK_SUPPORT_DIR}/CMakeLists.txt")
        add_subdirectory("${SWBAM_BENCHMARK_SUPPORT_DIR}" "${CMAKE_CURRENT_BINARY_DIR}/benchmark-support")
    else()
        add_library(swbam_benchmark_support INTERFACE)
        message(STATUS "Private RAM support unavailable: building disk-only app")
    endif()
endif()

add_library(swbam_cpe_algorithm_objects OBJECT
    slave/sort_mpi.cpp slave/collate_mpi.cpp slave/markdup_mpi.cpp slave/fixmate_mpi.cpp)
target_link_libraries(swbam_cpe_algorithm_objects PRIVATE swbam::cpe)
target_include_directories(swbam_cpe_algorithm_objects PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/include)

add_executable(RabbitBAM-MPI
    main.cpp CmdInfo.cpp
    commands/swbam_bam2bam_mpi.cpp
    commands/swbam_bam2sam_mpi.cpp
    commands/swbam_bam_reblock.c
    commands/swbam_fixmate_mpi.cpp
    commands/swbam_flagstat_mpi.cpp
    commands/swbam_io_check_mpi.cpp
    commands/swbam_mpi_common.cpp
    commands/swbam_sam2bam_mpi.cpp
    commands/swbam_stats_mpi.cpp
    algorithms/sort/swbam_sort_mpi.cpp
    algorithms/sort/swbam_sort_optimized_mpi.cpp
    algorithms/collate/swbam_collate_mpi.cpp
    algorithms/markdup/swbam_markdup_mpi.cpp
    algorithms/markdup/swbam_markdup_stream_mpi.cpp
    pipelines/swbam_dedup_pipeline_mpi.cpp
    pipelines/swbam_dedup_workflow_mpi.cpp
    $<TARGET_OBJECTS:swbam_cpe_algorithm_objects>)
target_compile_definitions(RabbitBAM-MPI PRIVATE ENABLE_MPI_BAM2BAM)
target_compile_options(RabbitBAM-MPI PRIVATE -Werror=format)
target_include_directories(RabbitBAM-MPI PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/include ${CMAKE_CURRENT_SOURCE_DIR}/third_party)
target_link_libraries(RabbitBAM-MPI PRIVATE swbam::swbam swbam_benchmark_support)
add_custom_command(TARGET RabbitBAM-MPI POST_BUILD
    COMMAND /bin/sh -c "printf '\\002' | dd of='$<TARGET_FILE:RabbitBAM-MPI>' bs=1 seek=9 count=1 conv=notrunc status=none"
    VERBATIM)

option(USE_SWLU "Enable SWLU profiling library" OFF)
if(USE_SWLU)
    find_path(SWLU_INCLUDE_DIR swlu.h HINTS ${SWLU_ROOT}/include)
    find_library(SWLU_LIBRARY swlu HINTS ${SWLU_ROOT})
    if(NOT SWLU_INCLUDE_DIR OR NOT SWLU_LIBRARY)
        message(FATAL_ERROR "Set SWLU_ROOT to the SWLU profiling installation")
    endif()
    target_compile_definitions(RabbitBAM-MPI PRIVATE USE_SWLU)
    target_include_directories(RabbitBAM-MPI PRIVATE ${SWLU_INCLUDE_DIR})
    target_link_libraries(RabbitBAM-MPI PRIVATE ${SWLU_LIBRARY})
endif()
install(TARGETS RabbitBAM-MPI RUNTIME DESTINATION bin)

option(SWBAM_BUILD_MARKDUP_HALO_TESTS "Build the MPI/CPE markdup halo regression probe" OFF)
if(SWBAM_BUILD_MARKDUP_HALO_TESTS)
    add_executable(swbam-markdup-halo-regression
        ../tools/markdup_boundary_regression.cpp
        algorithms/markdup/swbam_markdup_stream_mpi.cpp
        $<TARGET_OBJECTS:swbam_cpe_algorithm_objects>)
    target_include_directories(swbam-markdup-halo-regression PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/include ${CMAKE_CURRENT_SOURCE_DIR}/third_party)
    target_compile_options(swbam-markdup-halo-regression PRIVATE -ffunction-sections -fdata-sections)
    target_link_options(swbam-markdup-halo-regression PRIVATE -Wl,--gc-sections)
    target_link_libraries(swbam-markdup-halo-regression PRIVATE swbam::swbam swbam_benchmark_support)
    add_custom_command(TARGET swbam-markdup-halo-regression POST_BUILD
        COMMAND /bin/sh -c "printf '\\002' | dd of='$<TARGET_FILE:swbam-markdup-halo-regression>' bs=1 seek=9 count=1 conv=notrunc status=none"
        VERBATIM)
endif()
