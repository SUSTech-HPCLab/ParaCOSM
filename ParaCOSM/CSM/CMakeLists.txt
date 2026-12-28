cmake_minimum_required(VERSION 3.16)

project(CSM LANGUAGES CXX)
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
find_package(TBB REQUIRED)
find_package(OpenMP REQUIRED)
message(STATUS "C++ compiler: ${CMAKE_CXX_COMPILER_ID} ${CMAKE_CXX_COMPILER_VERSION}")

option(PCSM_ENABLE_CUDA "Build the GPU update modes" ON)
if(PCSM_ENABLE_CUDA)
    if(NOT DEFINED CMAKE_CUDA_ARCHITECTURES)
        set(CMAKE_CUDA_ARCHITECTURES "70;80" CACHE STRING "CUDA targets (70=V100, 80=A100)")
    endif()
    enable_language(CUDA)
    set(CMAKE_CUDA_STANDARD 17)
    set(CMAKE_CUDA_STANDARD_REQUIRED ON)
    find_package(CUDAToolkit REQUIRED)
    message(STATUS "CUDA Toolkit: ${CUDAToolkit_VERSION}")
    message(STATUS "CUDA architectures: ${CMAKE_CUDA_ARCHITECTURES}")
endif()

# -----------------------------
# 4. Source files
# -----------------------------
set(MATCH matching_executor)
set(UTILS utils)
set(GRAPH graph_storage)

set(IEDYN ${MATCH}/Iedyn)
set(GRAPHFLOW ${MATCH}/GraphFlow)
set(SYMBI ${MATCH}/SymBi)
set(SJ_TREE ${MATCH}/SJTree)
set(TURBOFLUX ${MATCH}/TurboFlux)

set(PARALLEL_SYMBI ${MATCH}/Parallel_SymBi)
set(PARALLEL_TURBOFLUX ${MATCH}/Parallel_TurboFlux)
set(PARALLEL_GRAPHFLOW ${MATCH}/Parallel_GraphFlow)
set(PARALLEL_NEWSP ${MATCH}/Parallel_NewSP)
set(PARALLEL_CALIG ${MATCH}/Parallel_CaLiG)

set(SRC_FILES
    ${MATCH}/main.cpp
    ${MATCH}/matching.cpp

    ${IEDYN}/iedyn.cpp
    ${SYMBI}/symbi.cpp
    ${TURBOFLUX}/turboflux.cpp
    ${GRAPHFLOW}/graphflow.cpp
    ${SJ_TREE}/sj_tree.cpp

    ${PARALLEL_SYMBI}/parrallel_symbi.cpp
    ${PARALLEL_TURBOFLUX}/parallel_turboflux.cpp
    ${PARALLEL_GRAPHFLOW}/parallel_graphflow.cpp
    ${PARALLEL_GRAPHFLOW}/taskflow_updates.cpp
    ${PARALLEL_CALIG}/parallel_calig_class.cpp
    ${PARALLEL_NEWSP}/newsp_adapter.cpp
    # ${PARALLEL_NEWSP}/parallel_newsp.cpp

    ${GRAPH}/graph.cpp
    ${GRAPH}/induced_graph.cpp

    ${UTILS}/globals.cpp

    core/inner_executor/FindMatchesKernel.cpp
    # core/FindMatchesKernel_simplified.cpp
    core/inner_executor/inner_executor.cpp
    core/inter_executor/inter_executor.cpp

    core/inter_executor/safe_updates.cpp
)

add_executable(csm ${SRC_FILES})
if(PCSM_ENABLE_CUDA)
    target_sources(csm PRIVATE
        core/gpu/gpu_classifier.cu
        core/gpu/gpu_candidate_filter.cu
        core/gpu/gpu_search.cu
        core/gpu/gpu_bfs_search.cu
    )
    target_link_libraries(csm PRIVATE CUDA::cudart)
else()
    target_compile_definitions(csm PRIVATE PCSM_CPU_ONLY)
endif()

target_include_directories(csm PRIVATE
    ${CMAKE_SOURCE_DIR}
    ${CMAKE_SOURCE_DIR}/external
)

target_compile_options(csm PRIVATE
    $<$<COMPILE_LANGUAGE:CXX>:-O3>
    $<$<COMPILE_LANGUAGE:CXX>:-Wall>
    $<$<COMPILE_LANGUAGE:CUDA>:-O3>
)

# -----------------------------
# 8. Link libraries
# -----------------------------
target_link_libraries(csm PRIVATE 
    TBB::tbb
    OpenMP::OpenMP_CXX
    pthread
)

# -----------------------------
# 9. Standalone CaLiG executable
# -----------------------------
add_executable(parallel_calig
    ${MATCH}/Parallel_CaLiG/parallel_calig.cpp
)

target_link_libraries(parallel_calig PRIVATE 
    pthread
    OpenMP::OpenMP_CXX
)


add_executable(calig
    ${MATCH}/CaLiG/calig.cpp
)

target_link_libraries(calig PRIVATE 
    pthread
    OpenMP::OpenMP_CXX
)



### -----------------------------
### 10. Standalone Parallel_NewSP executable
### -----------------------------
add_executable(parallel_newsp
    ${PARALLEL_NEWSP}/matching/CSMPP.cpp
    ${PARALLEL_NEWSP}/matching/main.cpp
    ${PARALLEL_NEWSP}/matching/matching.cpp
    ${PARALLEL_NEWSP}/graph/graph.cpp
    ${PARALLEL_NEWSP}/graph/induced_graph.cpp
    ${PARALLEL_NEWSP}/DecisionMakingSystem/DecisionMakingSystem.cpp
    ${PARALLEL_NEWSP}/utils/globals.cpp
    
)

target_include_directories(parallel_newsp PRIVATE
    ${PARALLEL_NEWSP}
    ${PARALLEL_NEWSP}/matching
    ${PARALLEL_NEWSP}/graph
    ${PARALLEL_NEWSP}/DecisionMakingSystem
    ${PARALLEL_NEWSP}/configuration
    ${PARALLEL_NEWSP}/utils
)

target_link_libraries(parallel_newsp PRIVATE
    pthread
    OpenMP::OpenMP_CXX
)


set_target_properties(csm parallel_calig calig parallel_newsp PROPERTIES
    RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin
)

include(CTest)
if(BUILD_TESTING)
    include(tests/SafeUpdateTests.cmake)
endif()
