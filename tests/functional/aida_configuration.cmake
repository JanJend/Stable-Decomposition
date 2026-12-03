set(work "${CMAKE_CURRENT_BINARY_DIR}/aida-configuration-fixtures")
function(check_configuration name expected)
    execute_process(COMMAND "${CMAKE_COMMAND}" -S "${SOURCE}" -B "${work}/${name}"
        -DBUILD_TESTING=OFF -DPRUNING_FETCH_DEPS=OFF "-DCLI11_INCLUDE_DIR=${CLI11}" "-DPERSISTENCE_ALGEBRA_DIR=${ALGEBRA}"
        ${ARGN}
        RESULT_VARIABLE result OUTPUT_VARIABLE stdout ERROR_VARIABLE stderr TIMEOUT 15)
    string(FIND "${stdout}" "AIDA support: ${expected}" found)
    if(NOT result EQUAL 0 OR found EQUAL -1)
        message(FATAL_ERROR "AIDA configuration ${name} failed: ${stdout}\n${stderr}")
    endif()
endfunction()

# Explicit invalid paths fail rather than silently fetching a different checkout.
execute_process(COMMAND "${CMAKE_COMMAND}" -S "${SOURCE}" -B "${work}/missing"
    -DBUILD_TESTING=OFF -DPRUNING_FETCH_DEPS=OFF "-DCLI11_INCLUDE_DIR=${CLI11}"
    "-DPERSISTENCE_ALGEBRA_DIR=${ALGEBRA}" "-DAIDA_DIR=${work}/missing-aida"
    RESULT_VARIABLE result OUTPUT_VARIABLE stdout ERROR_VARIABLE stderr)
if(result EQUAL 0 OR NOT stderr MATCHES "not a usable AIDA checkout")
    message(FATAL_ERROR "An invalid explicit AIDA path must fail: ${stdout} ${stderr}")
endif()
check_configuration(opt-out "disabled by PRUNING_WITH_AIDA=OFF" "-DAIDA_DIR=${AIDA}" -DPRUNING_WITH_AIDA=OFF)

if(EXISTS "${AIDA}/CMakeLists.txt" AND EXISTS "${AIDA}/include/aida_interface.hpp")
    check_configuration(available "enabled" "-DAIDA_DIR=${AIDA}" -DPRUNING_PARAMETER_COUNT=2)
    check_configuration(available "enabled" -DPRUNING_PARAMETER_COUNT=3)
    check_configuration(available "enabled" -DPRUNING_PARAMETER_COUNT=4)
    check_configuration(available "enabled" -DPRUNING_PARAMETER_COUNT=2)
    # An explicit opt-out persists across parameter-count changes.
    check_configuration(opt-out "disabled by PRUNING_WITH_AIDA=OFF" -DPRUNING_PARAMETER_COUNT=3)
    check_configuration(opt-out "disabled by PRUNING_WITH_AIDA=OFF" -DPRUNING_PARAMETER_COUNT=2)
endif()
