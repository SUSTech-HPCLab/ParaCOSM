add_executable(safe_update_invariants tests/safe_update_invariants.cpp)
add_executable(safe_update_blocks tests/safe_update_blocks.cpp graph_storage/graph.cpp)
foreach(name IN ITEMS invariants blocks)
    target_link_libraries(safe_update_${name} PRIVATE TBB::tbb pthread OpenMP::OpenMP_CXX)
    target_include_directories(safe_update_${name} PRIVATE ${CMAKE_CURRENT_SOURCE_DIR} ${CMAKE_CURRENT_SOURCE_DIR}/external)
    add_test(NAME safe_update.${name} COMMAND safe_update_${name})
    set_tests_properties(safe_update.${name} PROPERTIES LABELS safe_update TIMEOUT 30)
endforeach()

find_package(Python3 QUIET COMPONENTS Interpreter)
if(NOT Python3_Interpreter_FOUND)
    message(WARNING "Python 3 unavailable. Only Safe Update C++ tests are registered.")
    return()
endif()

# The Python oracles invoke the built CLI on temporary graphs. Keep their
# source paths stable for older experiment scripts and run serially because
# individual checks already launch OpenMP teams and test CPU affinity.
function(add_safe_update_test name script)
    add_test(NAME safe_update.${name}
        COMMAND "${Python3_EXECUTABLE}" -B "${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_${script}.py"
                "$<TARGET_FILE:csm>" ${ARGN})
    set_tests_properties(safe_update.${name} PROPERTIES
        LABELS safe_update RUN_SERIAL TRUE TIMEOUT 300
        ENVIRONMENT "OMP_WAIT_POLICY=PASSIVE;PCSM_SAFE_VERIFY=1;PYTHONOPTIMIZE=0")
endfunction()

foreach(test IN ITEMS batch_labels safe_parallel safe_updates safe_init partitions
        parallel_write replay adaptive projection factors leaf_runs locality
        multicycle suffix split recursive auto_dcs cost quotient replay_indexes wide_counts)
    add_safe_update_test(${test} ${test})
endforeach()

if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
    add_safe_update_test(leaf_index leaf_index)
    add_safe_update_test(recursive_numa recursive --numa)
    set_tests_properties(safe_update.recursive_numa PROPERTIES SKIP_REGULAR_EXPRESSION "SKIP ")
endif()

add_test(NAME safe_update.taskflow_insertions
    COMMAND "${Python3_EXECUTABLE}" -B "${CMAKE_CURRENT_SOURCE_DIR}/scripts/test_taskflow_updates.py"
            "$<TARGET_FILE:csm>")
set_tests_properties(safe_update.taskflow_insertions PROPERTIES LABELS safe_update
    RUN_SERIAL TRUE TIMEOUT 300 ENVIRONMENT "OMP_WAIT_POLICY=PASSIVE;PYTHONOPTIMIZE=0")

add_custom_target(check-safe-update
    COMMAND "${CMAKE_CTEST_COMMAND}" -C "$<CONFIG>" -L "^safe_update$" --output-on-failure
    DEPENDS csm safe_update_invariants safe_update_blocks USES_TERMINAL VERBATIM)

add_test(NAME safe_update.batch_modes
    COMMAND "${Python3_EXECUTABLE}" -B "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_update_modes.py"
            "$<TARGET_FILE:csm>")
set_tests_properties(safe_update.batch_modes PROPERTIES LABELS safe_update
    RUN_SERIAL TRUE TIMEOUT 240)

add_test(NAME safe_update.incremental_counts
    COMMAND "${Python3_EXECUTABLE}" -B "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_incremental_counts.py"
            "$<TARGET_FILE:csm>")
set_tests_properties(safe_update.incremental_counts PROPERTIES LABELS safe_update RUN_SERIAL TRUE
    TIMEOUT 240 ENVIRONMENT "OMP_WAIT_POLICY=PASSIVE;PYTHONOPTIMIZE=0")

foreach(algorithm IN ITEMS parallel_turboflux parallel_symbi parallel_newsp parallel_calig)
    add_safe_update_test(${algorithm} safe_parallel ${algorithm})
    set_property(TEST safe_update.${algorithm} APPEND PROPERTY ENVIRONMENT PCSM_SAFE_DCS=byte)
    add_safe_update_test(${algorithm}_bits safe_parallel ${algorithm})
    add_safe_update_test(${algorithm}_auto safe_parallel ${algorithm})
    add_safe_update_test(${algorithm}_cost safe_parallel ${algorithm})
    set_property(TEST safe_update.${algorithm}_cost APPEND PROPERTY ENVIRONMENT PCSM_SAFE_DCS=cost)
    set_property(TEST safe_update.${algorithm}_auto APPEND PROPERTY ENVIRONMENT PCSM_SAFE_DCS=auto)
    set_property(TEST safe_update.${algorithm}_bits APPEND PROPERTY ENVIRONMENT PCSM_SAFE_DCS=bits)
endforeach()
