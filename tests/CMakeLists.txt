find_package(Python3 REQUIRED COMPONENTS Interpreter)

set(GSS_TEST_DATA ${CMAKE_CURRENT_SOURCE_DIR}/data)
set(GSS_TEST_WORK ${CMAKE_CURRENT_BINARY_DIR}/work)

# ---- unit tests (Fortran programs linked against the library) ---------------------------
foreach(name test_csf_space test_rdm_identities)
    add_executable(${name} unit/${name}.F90)
    set_target_properties(${name} PROPERTIES Fortran_PREPROCESS ON
                                             RUNTIME_OUTPUT_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
    target_link_libraries(${name} PRIVATE gss)
    add_test(NAME unit_${name} COMMAND ${name})
    set_tests_properties(unit_${name} PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1"
                                                 LABELS unit)
endforeach()

# full-space energies against PySCF full CI: one test per line of tests/data/fci_energies.txt
file(STRINGS ${GSS_TEST_DATA}/fci_energies.txt GSS_FCI_LINES REGEX "^[^#]")
foreach(line ${GSS_FCI_LINES})
    string(REGEX MATCH "^([^ ]+) ([0-9]+) (-?[0-9]+)" _ "${line}")
    set(fcidump ${CMAKE_MATCH_1})
    set(stot ${CMAKE_MATCH_2})
    set(irrep ${CMAKE_MATCH_3})
    string(REPLACE ".FciDmp" "" stem ${fcidump})
    set(name unit_fci_${stem}_2S${stot}_irrep${irrep})
    add_test(NAME ${name}
             COMMAND Python3::Interpreter -I ${CMAKE_CURRENT_SOURCE_DIR}/tools/check_fci.py
                     $<TARGET_FILE:guga_subspace_solver> ${GSS_TEST_DATA} ${GSS_TEST_WORK}/fci
                     --only ${fcidump} ${stot} ${irrep})
    set_tests_properties(${name} PROPERTIES LABELS unit)
endforeach()

# ---- regression tests against the NECI-based binary (tests/regression/<case>/ref) -------
file(GLOB GSS_CASES RELATIVE ${CMAKE_CURRENT_SOURCE_DIR}/regression ${CMAKE_CURRENT_SOURCE_DIR}/regression/*)
list(SORT GSS_CASES)
foreach(case ${GSS_CASES})
    if(IS_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/regression/${case})
        add_test(NAME regression_${case}
                 COMMAND Python3::Interpreter -I ${CMAKE_CURRENT_SOURCE_DIR}/tools/run_regression.py
                         $<TARGET_FILE:guga_subspace_solver> ${CMAKE_CURRENT_SOURCE_DIR}/regression/${case}
                         ${GSS_TEST_DATA} ${GSS_TEST_WORK}/${case})
        set_tests_properties(regression_${case} PROPERTIES LABELS regression)
    endif()
endforeach()
