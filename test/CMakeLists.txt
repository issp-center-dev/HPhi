# include guard for CMakeLists.txt
if(${CMAKE_PROJECT_NAME} STREQUAL "Project")
    message(FATAL_ERROR "cmake should not be executed directly in subdirectory.")
endif(${CMAKE_PROJECT_NAME} STREQUAL "Project")

# Macro for adding standard tests
macro(add_hphi_test test_name)
    add_test(
        NAME ${test_name}
        COMMAND ${CMAKE_SOURCE_DIR}/test/${test_name}.sh
    )
endmacro()

# Macro for adding tests with CMAKE_SOURCE_DIR argument
macro(add_hphi_test_with_srcdir test_name)
    add_test(
        NAME ${test_name}
        COMMAND ${CMAKE_SOURCE_DIR}/test/${test_name}.sh ${CMAKE_SOURCE_DIR}
    )
endmacro()

# Macro for MPI tests requiring runtime MPIRUN precheck.
# mode: min:<N>, exact:<N>, or pow:<N>
#   min:<N>   run if MPI ranks >= N (skipped if MPIRUN is unset)
#   exact:<N> run if MPI ranks == N (skipped if MPIRUN is unset)
#   pow:<N>   run if MPI ranks == N^k, k >= 0 (run in serial if MPIRUN is
#             unset); e.g. pow:3 for spin-1 models
macro(add_hphi_mpi_test test_name mode)
    add_test(
        NAME ${test_name}
        COMMAND /bin/sh ${CMAKE_SOURCE_DIR}/test/run_with_mpi_precheck.sh
                ${mode} ${CMAKE_SOURCE_DIR}/test/${test_name}.sh
    )
    set_tests_properties(
        ${test_name}
        PROPERTIES SKIP_RETURN_CODE 77
    )
endmacro()

# Macro for MPI tests with CMAKE_SOURCE_DIR argument and precheck.
macro(add_hphi_mpi_test_with_srcdir test_name mode)
    add_test(
        NAME ${test_name}
        COMMAND /bin/sh ${CMAKE_SOURCE_DIR}/test/run_with_mpi_precheck.sh
                ${mode} ${CMAKE_SOURCE_DIR}/test/${test_name}.sh ${CMAKE_SOURCE_DIR}
    )
    set_tests_properties(
        ${test_name}
        PROPERTIES SKIP_RETURN_CODE 77
    )
endmacro()

# Numerical BLAS/LAPACK smoke test; execute it on the actual compute nodes
# as well as the build host. Share HPhi's linked library set.
get_target_property(_hphi_blas_check_libraries HPhi LINK_LIBRARIES)
set(_hphi_blas_check_sources
    ${CMAKE_SOURCE_DIR}/src/blas_check.c
    ${CMAKE_SOURCE_DIR}/test/unit/blas_check_driver.c)
add_executable(unittest_blas_check ${_hphi_blas_check_sources})
target_include_directories(unittest_blas_check PRIVATE ${CMAKE_SOURCE_DIR}/src/include)
target_link_libraries(unittest_blas_check ${_hphi_blas_check_libraries})
add_test(NAME unittest_blas_check COMMAND unittest_blas_check)
set_tests_properties(unittest_blas_check PROPERTIES LABELS "unit;blas;validation" TIMEOUT 60)
if(MPI_FOUND AND MPIEXEC_EXECUTABLE)
    add_test(NAME unittest_blas_check_mpi
        COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:unittest_blas_check>
                ${MPIEXEC_POSTFLAGS})
    set_tests_properties(unittest_blas_check_mpi PROPERTIES
        LABELS "unit;blas;mpi;validation" TIMEOUT 60)
endif()

# Fault injection is test-only, using the GNU-compatible Linux linker.
# Do not add a runtime bypass or fault-injection environment to HPhi itself.
if(CMAKE_SYSTEM_NAME STREQUAL "Linux" AND
   CMAKE_C_COMPILER_ID MATCHES "^(GNU|Clang)$")
    add_executable(unittest_blas_check_fault ${_hphi_blas_check_sources}
        ${CMAKE_SOURCE_DIR}/test/unit/blas_check_fault.c)
    target_include_directories(unittest_blas_check_fault PRIVATE ${CMAKE_SOURCE_DIR}/src/include)
    target_link_libraries(unittest_blas_check_fault ${_hphi_blas_check_libraries})
    set_property(TARGET unittest_blas_check_fault APPEND_STRING PROPERTY LINK_FLAGS
        " -Wl,--wrap=zheev_ -Wl,--wrap=zheevd_")
    foreach(_solver ZHEEV ZHEEVD)
        foreach(_fault eigenvalue residual orthogonality nan nan-vector info)
            set(_test unittest_blas_check_${_solver}_${_fault})
            add_test(NAME ${_test}
                COMMAND python3 ${CMAKE_SOURCE_DIR}/test/unit/blas_check_assert.py
                    --solver ${_solver} --fault ${_fault} --
                    $<TARGET_FILE:unittest_blas_check_fault>)
            set_tests_properties(${_test} PROPERTIES
                LABELS "unit;blas;fault;validation" TIMEOUT 60)
        endforeach()
    endforeach()
    if(MPI_FOUND AND MPIEXEC_EXECUTABLE)
        add_test(NAME unittest_blas_check_mpi_rank_fault
            COMMAND python3 ${CMAKE_SOURCE_DIR}/test/unit/blas_check_assert.py
                --solver ZHEEVD --fault eigenvalue --rank 1 --
                ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:unittest_blas_check_fault>
                ${MPIEXEC_POSTFLAGS})
        set_tests_properties(unittest_blas_check_mpi_rank_fault PROPERTIES
            LABELS "unit;blas;fault;mpi;validation" TIMEOUT 60)
    endif()
endif()

add_executable(unittest_restart_manifest
    ${CMAKE_SOURCE_DIR}/test/unit/restart_manifest_check.c
    ${CMAKE_SOURCE_DIR}/src/restart_manifest.c)
target_include_directories(unittest_restart_manifest PRIVATE
    ${CMAKE_SOURCE_DIR}/src/include
    ${CMAKE_SOURCE_DIR}/test/unit)
add_test(NAME unittest_restart_manifest COMMAND unittest_restart_manifest)
set_tests_properties(unittest_restart_manifest PROPERTIES LABELS "unit;restart")

add_executable(unittest_restart_manifest_io
    ${CMAKE_SOURCE_DIR}/test/unit/restart_manifest_io_check.c
    ${CMAKE_SOURCE_DIR}/src/restart_manifest.c
    ${CMAKE_SOURCE_DIR}/src/restart_manifest_io.c
    ${CMAKE_SOURCE_DIR}/src/wrapperMPI.c
    ${CMAKE_SOURCE_DIR}/src/global.c
    ${CMAKE_SOURCE_DIR}/src/splash.c)
target_include_directories(unittest_restart_manifest_io PRIVATE
    ${CMAKE_SOURCE_DIR}/src/include
    ${CMAKE_SOURCE_DIR}/test/unit)
target_compile_definitions(unittest_restart_manifest_io PRIVATE
    DSFMT_MEXP=19937 HPHI_TEST_RESTART_IO)
target_link_libraries(unittest_restart_manifest_io m ${HPHI_OPENMP_C_LIBRARIES})
if(MPI_FOUND)
    target_link_libraries(unittest_restart_manifest_io ${MPI_C_LIBRARIES})
endif()
add_test(NAME unittest_restart_manifest_io COMMAND unittest_restart_manifest_io)
set_tests_properties(unittest_restart_manifest_io PROPERTIES LABELS "unit;restart")
if(MPI_FOUND)
    add_test(NAME unittest_restart_manifest_io_mpi
        COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 4
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:unittest_restart_manifest_io>
                ${MPIEXEC_POSTFLAGS})
    set_tests_properties(unittest_restart_manifest_io_mpi PROPERTIES
        LABELS "unit;restart;mpi" PROCESSORS 4)
    add_test(NAME unittest_restart_manifest_io_mpi_rank_local_assertion
        COMMAND /bin/sh ${CMAKE_SOURCE_DIR}/test/restart_manifest_io_assertion.sh
                ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 4
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:unittest_restart_manifest_io>
                --rank-local-assertion ${MPIEXEC_POSTFLAGS})
    set_tests_properties(unittest_restart_manifest_io_mpi_rank_local_assertion
        PROPERTIES LABELS "unit;restart;mpi" PROCESSORS 4 TIMEOUT 30)
endif()

add_executable(unittest_restart_output
    ${CMAKE_SOURCE_DIR}/test/unit/restart_output_check.c
    ${CMAKE_SOURCE_DIR}/src/restart_output_core.c)
target_include_directories(unittest_restart_output PRIVATE
    ${CMAKE_SOURCE_DIR}/src/include
    ${CMAKE_SOURCE_DIR}/test/unit)
target_compile_definitions(unittest_restart_output PRIVATE HPHI_TEST_RESTART_IO)
add_test(NAME unittest_restart_output COMMAND unittest_restart_output)
set_tests_properties(unittest_restart_output PROPERTIES LABELS "unit;restart")

# The solvers added to the bundled Komega library: built, linked and called
# with HPhi's conventions (serial and MPI).
add_executable(unittest_komega_new_solvers
    ${CMAKE_SOURCE_DIR}/test/unit/komega_new_solvers_check.c)
target_include_directories(unittest_komega_new_solvers PRIVATE
    ${CMAKE_SOURCE_DIR}/src/komega)
target_link_libraries(unittest_komega_new_solvers komega ${LAPACK_LIBRARIES} m
    ${HPHI_OPENMP_C_LIBRARIES})
if(MPI_FOUND)
    target_link_libraries(unittest_komega_new_solvers ${MPI_C_LIBRARIES})
endif()
add_test(NAME unittest_komega_new_solvers
    # One process; ${MPIRUNFC} as for unittest_komega_bicg_nonfinite below.
    COMMAND sh -c "exec \$MPIRUNFC \"\$1\""
            _ "$<TARGET_FILE:unittest_komega_new_solvers>")
set_tests_properties(unittest_komega_new_solvers PROPERTIES LABELS "unit;komega" TIMEOUT 60)
if(MPI_FOUND)
    # Fixed process counts through CMake's launcher, as unittest_restart_*_mpi.
    foreach(np 2 4)
        add_test(NAME unittest_komega_new_solvers_mpi_np${np}
            COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${np}
                    ${MPIEXEC_PREFLAGS} $<TARGET_FILE:unittest_komega_new_solvers>
                    ${MPIEXEC_POSTFLAGS})
        set_tests_properties(unittest_komega_new_solvers_mpi_np${np} PROPERTIES
            LABELS "unit;komega;mpi" PROCESSORS ${np} TIMEOUT 60)
    endforeach()
endif()

add_executable(unittest_symmetry_kondo
    ${CMAKE_SOURCE_DIR}/test/unittest_symmetry_kondo.c
    ${CMAKE_SOURCE_DIR}/src/makeHamSym.c
    ${CMAKE_SOURCE_DIR}/src/symmetry_basis.c
    ${CMAKE_SOURCE_DIR}/src/symmetry_diagonal.c
    ${CMAKE_SOURCE_DIR}/src/symmetry_kondo_terms.c
    ${CMAKE_SOURCE_DIR}/src/symmetry_terms.c
    ${CMAKE_SOURCE_DIR}/src/symmetry_directory.c
    ${CMAKE_SOURCE_DIR}/src/symmetry_distribution.c
    ${CMAKE_SOURCE_DIR}/src/symmetry_matvec_plan.c
    ${CMAKE_SOURCE_DIR}/src/symmetry_memory_policy.c
    ${CMAKE_SOURCE_DIR}/src/symmetry_mpi_exchange.c
    ${CMAKE_SOURCE_DIR}/src/symmetry_state_enumerator.c
    ${CMAKE_SOURCE_DIR}/src/symmetry_kondo.c
    ${CMAKE_SOURCE_DIR}/src/symmetry_vector_halo.c
    ${CMAKE_SOURCE_DIR}/src/mltplySpinSym.c
    ${CMAKE_SOURCE_DIR}/src/bitcalc.c
    ${CMAKE_SOURCE_DIR}/src/ErrorMessage.c)
target_include_directories(unittest_symmetry_kondo
    PRIVATE ${CMAKE_SOURCE_DIR}/src/include)
target_compile_definitions(unittest_symmetry_kondo PRIVATE
    DSFMT_MEXP=19937)
target_link_libraries(unittest_symmetry_kondo m ${HPHI_OPENMP_C_LIBRARIES})
if(MPI_FOUND)
    target_link_libraries(unittest_symmetry_kondo ${MPI_C_LIBRARIES})
endif()
add_test(NAME unittest_symmetry_kondo
    COMMAND unittest_symmetry_kondo)
set_tests_properties(unittest_symmetry_kondo
    PROPERTIES LABELS "unit;symmetry")

add_executable(unittest_symmetry_basis
    ${CMAKE_SOURCE_DIR}/test/unittest_symmetry_basis.c
    ${CMAKE_SOURCE_DIR}/src/makeHamSym.c
    ${CMAKE_SOURCE_DIR}/src/symmetry_basis.c
    ${CMAKE_SOURCE_DIR}/src/symmetry_diagonal.c
    ${CMAKE_SOURCE_DIR}/src/symmetry_kondo_terms.c
    ${CMAKE_SOURCE_DIR}/src/symmetry_terms.c
    ${CMAKE_SOURCE_DIR}/src/symmetry_directory.c
    ${CMAKE_SOURCE_DIR}/src/symmetry_distribution.c
    ${CMAKE_SOURCE_DIR}/src/symmetry_matvec_plan.c
    ${CMAKE_SOURCE_DIR}/src/symmetry_memory_policy.c
    ${CMAKE_SOURCE_DIR}/src/symmetry_mpi_exchange.c
    ${CMAKE_SOURCE_DIR}/src/symmetry_state_enumerator.c
    ${CMAKE_SOURCE_DIR}/src/symmetry_kondo.c
    ${CMAKE_SOURCE_DIR}/src/symmetry_vector_halo.c
    ${CMAKE_SOURCE_DIR}/src/mltplySpinSym.c
    ${CMAKE_SOURCE_DIR}/src/bitcalc.c
    ${CMAKE_SOURCE_DIR}/src/ErrorMessage.c)
target_include_directories(unittest_symmetry_basis
    PRIVATE ${CMAKE_SOURCE_DIR}/src/include)
target_compile_definitions(unittest_symmetry_basis PRIVATE
    DSFMT_MEXP=19937 HPHI_SYMMETRY_PARITY_VERIFY
    HPHI_SYMMETRY_CANONICAL_VERIFY HPHI_SYMMETRY_SPIN_VERIFY
    HPHI_SYMMETRY_HALO_BITSET_CAP_BYTES=1
    HPHI_SYMMETRY_DISTRIBUTION_MEMORY_BYTES=16384
    HPHI_SYMMETRY_DIRECTORY_MEMORY_BYTES=16384
    HPHI_SYMMETRY_PLAN_BLOCK_MEMORY_BYTES=1073741824)
target_link_libraries(unittest_symmetry_basis m ${HPHI_OPENMP_C_LIBRARIES})
if(MPI_FOUND)
    target_link_libraries(unittest_symmetry_basis ${MPI_C_LIBRARIES})
endif()
add_test(NAME unittest_symmetry_basis
    COMMAND unittest_symmetry_basis)
set_tests_properties(unittest_symmetry_basis
    PROPERTIES LABELS "unit;symmetry")

add_executable(unittest_symmetry_kondo_terms
    ${CMAKE_SOURCE_DIR}/test/unittest_symmetry_kondo_terms.c
    ${CMAKE_SOURCE_DIR}/src/symmetry_kondo.c
    ${CMAKE_SOURCE_DIR}/src/symmetry_diagonal.c
    ${CMAKE_SOURCE_DIR}/src/symmetry_kondo_terms.c
    ${CMAKE_SOURCE_DIR}/src/symmetry_terms.c)
target_include_directories(unittest_symmetry_kondo_terms
    PRIVATE ${CMAKE_SOURCE_DIR}/src/include)
target_compile_definitions(unittest_symmetry_kondo_terms PRIVATE DSFMT_MEXP=19937)
target_link_libraries(unittest_symmetry_kondo_terms m ${HPHI_OPENMP_C_LIBRARIES})
if(MPI_FOUND)
    target_link_libraries(unittest_symmetry_kondo_terms ${MPI_C_LIBRARIES})
endif()
add_test(NAME unittest_symmetry_kondo_terms COMMAND unittest_symmetry_kondo_terms)
set_tests_properties(unittest_symmetry_kondo_terms PROPERTIES LABELS "unit;symmetry")

add_executable(unittest_symmetry_spingc_terms
    ${CMAKE_SOURCE_DIR}/test/unittest_symmetry_spingc_terms.c
    ${CMAKE_SOURCE_DIR}/src/symmetry_kondo.c
    ${CMAKE_SOURCE_DIR}/src/symmetry_diagonal.c
    ${CMAKE_SOURCE_DIR}/src/symmetry_kondo_terms.c
    ${CMAKE_SOURCE_DIR}/src/symmetry_terms.c)
target_include_directories(unittest_symmetry_spingc_terms
    PRIVATE ${CMAKE_SOURCE_DIR}/src/include)
target_compile_definitions(unittest_symmetry_spingc_terms PRIVATE
    DSFMT_MEXP=19937)
target_link_libraries(unittest_symmetry_spingc_terms m ${HPHI_OPENMP_C_LIBRARIES})
if(MPI_FOUND)
    target_link_libraries(unittest_symmetry_spingc_terms ${MPI_C_LIBRARIES})
endif()
add_test(NAME unittest_symmetry_spingc_terms
    COMMAND unittest_symmetry_spingc_terms)
set_tests_properties(unittest_symmetry_spingc_terms
    PROPERTIES LABELS "unit;symmetry")

add_executable(unittest_symmetry_correlation
    ${CMAKE_SOURCE_DIR}/test/unittest_symmetry_correlation.c
    ${CMAKE_SOURCE_DIR}/src/makeHamSym.c
    ${CMAKE_SOURCE_DIR}/src/symmetry_basis.c
    ${CMAKE_SOURCE_DIR}/src/symmetry_correlation.c
    ${CMAKE_SOURCE_DIR}/src/symmetry_diagonal.c
    ${CMAKE_SOURCE_DIR}/src/symmetry_kondo_terms.c
    ${CMAKE_SOURCE_DIR}/src/symmetry_terms.c
    ${CMAKE_SOURCE_DIR}/src/symmetry_directory.c
    ${CMAKE_SOURCE_DIR}/src/symmetry_distribution.c
    ${CMAKE_SOURCE_DIR}/src/symmetry_matvec_plan.c
    ${CMAKE_SOURCE_DIR}/src/symmetry_memory_policy.c
    ${CMAKE_SOURCE_DIR}/src/symmetry_mpi_exchange.c
    ${CMAKE_SOURCE_DIR}/src/symmetry_state_enumerator.c
    ${CMAKE_SOURCE_DIR}/src/symmetry_kondo.c
    ${CMAKE_SOURCE_DIR}/src/symmetry_vector_halo.c
    ${CMAKE_SOURCE_DIR}/src/mltplySpinSym.c
    ${CMAKE_SOURCE_DIR}/src/bitcalc.c
    ${CMAKE_SOURCE_DIR}/src/ErrorMessage.c)
target_include_directories(unittest_symmetry_correlation
    PRIVATE ${CMAKE_SOURCE_DIR}/src/include)
target_compile_definitions(unittest_symmetry_correlation PRIVATE
    DSFMT_MEXP=19937 HPHI_SYMMETRY_CANONICAL_VERIFY
    HPHI_SYMMETRY_CORRELATION_VERIFY
    HPHI_SYMMETRY_CORRELATION_BLOCK_TRANSITIONS=128
    HPHI_SYMMETRY_HALO_BITSET_CAP_BYTES=1
    HPHI_SYMMETRY_DISTRIBUTION_MEMORY_BYTES=16384
    HPHI_SYMMETRY_DIRECTORY_MEMORY_BYTES=16384
    HPHI_SYMMETRY_PLAN_BLOCK_MEMORY_BYTES=0)
target_link_libraries(unittest_symmetry_correlation m ${HPHI_OPENMP_C_LIBRARIES})
if(MPI_FOUND)
    target_link_libraries(unittest_symmetry_correlation ${MPI_C_LIBRARIES})
endif()
add_test(NAME unittest_symmetry_correlation
    COMMAND unittest_symmetry_correlation)
set_tests_properties(unittest_symmetry_correlation
    PROPERTIES LABELS "unit;symmetry")

if(MPI_FOUND)
    add_hphi_mpi_test(symmetry_rank_local_run_mpi min:2)
    set_tests_properties(symmetry_rank_local_run_mpi
        PROPERTIES LABELS "symmetry;mpi")
    add_hphi_mpi_test(symmetry_distributed_basis_mpi min:2)
    set_tests_properties(symmetry_distributed_basis_mpi
        PROPERTIES LABELS "symmetry;mpi")
endif()

add_executable(unittest_symmetry_distribution
    ${CMAKE_SOURCE_DIR}/test/unittest_symmetry_distribution.c
    ${CMAKE_SOURCE_DIR}/src/symmetry_distribution.c
    ${CMAKE_SOURCE_DIR}/src/symmetry_memory_policy.c
    ${CMAKE_SOURCE_DIR}/src/symmetry_mpi_exchange.c)
target_include_directories(unittest_symmetry_distribution
    PRIVATE ${CMAKE_SOURCE_DIR}/src/include)
target_compile_definitions(unittest_symmetry_distribution PRIVATE
    DSFMT_MEXP=19937
    HPHI_SYMMETRY_EXCHANGE_MESSAGE_BYTES=256
    HPHI_SYMMETRY_DISTRIBUTION_MEMORY_BYTES=16384)
target_link_libraries(unittest_symmetry_distribution m)
if(MPI_FOUND)
    target_link_libraries(unittest_symmetry_distribution ${MPI_C_LIBRARIES})
endif()
add_test(NAME unittest_symmetry_distribution
    COMMAND unittest_symmetry_distribution)
set_tests_properties(unittest_symmetry_distribution
    PROPERTIES LABELS "unit;symmetry")
if(MPI_FOUND)
    add_hphi_mpi_test(symmetry_distribution_mpi min:2)
    set_tests_properties(symmetry_distribution_mpi
        PROPERTIES LABELS "symmetry;mpi")
endif()

add_executable(unittest_symmetry_distribution_warning
    ${CMAKE_SOURCE_DIR}/test/unittest_symmetry_distribution.c
    ${CMAKE_SOURCE_DIR}/src/symmetry_distribution.c
    ${CMAKE_SOURCE_DIR}/src/symmetry_memory_policy.c
    ${CMAKE_SOURCE_DIR}/src/symmetry_mpi_exchange.c)
target_include_directories(unittest_symmetry_distribution_warning
    PRIVATE ${CMAKE_SOURCE_DIR}/src/include)
target_compile_definitions(unittest_symmetry_distribution_warning PRIVATE
    DSFMT_MEXP=19937
    HPHI_SYMMETRY_EXCHANGE_MESSAGE_BYTES=256
    HPHI_SYMMETRY_SAMPLE_COUNT_GLOBAL_WARNING_THRESHOLD=2
    HPHI_SYMMETRY_DISTRIBUTION_MEMORY_BYTES=16384)
target_link_libraries(unittest_symmetry_distribution_warning m)
if(MPI_FOUND)
    target_link_libraries(unittest_symmetry_distribution_warning
        ${MPI_C_LIBRARIES})
endif()
add_test(NAME unittest_symmetry_distribution_warning
    COMMAND unittest_symmetry_distribution_warning)
set_tests_properties(unittest_symmetry_distribution_warning
    PROPERTIES LABELS "unit;symmetry")
if(MPI_FOUND)
    add_hphi_mpi_test(symmetry_distribution_warning_mpi min:3)
    set_tests_properties(symmetry_distribution_warning_mpi
        PROPERTIES LABELS "symmetry;mpi")
endif()

add_executable(unittest_symmetry_directory
    ${CMAKE_SOURCE_DIR}/test/unittest_symmetry_directory.c
    ${CMAKE_SOURCE_DIR}/src/symmetry_directory.c
    ${CMAKE_SOURCE_DIR}/src/symmetry_memory_policy.c
    ${CMAKE_SOURCE_DIR}/src/symmetry_mpi_exchange.c)
target_include_directories(unittest_symmetry_directory
    PRIVATE ${CMAKE_SOURCE_DIR}/src/include)
target_compile_definitions(unittest_symmetry_directory PRIVATE
    DSFMT_MEXP=19937
    HPHI_SYMMETRY_EXCHANGE_MESSAGE_BYTES=256
    HPHI_SYMMETRY_DIRECTORY_MEMORY_BYTES=16384)
target_link_libraries(unittest_symmetry_directory m ${HPHI_OPENMP_C_LIBRARIES})
if(MPI_FOUND)
    target_link_libraries(unittest_symmetry_directory ${MPI_C_LIBRARIES})
endif()
add_test(NAME unittest_symmetry_directory
    COMMAND unittest_symmetry_directory)
set_tests_properties(unittest_symmetry_directory
    PROPERTIES LABELS "unit;symmetry")
if(MPI_FOUND)
    add_hphi_mpi_test(symmetry_directory_mpi min:2)
    set_tests_properties(symmetry_directory_mpi
        PROPERTIES LABELS "symmetry;mpi")
endif()

add_executable(unittest_symmetry_memory_policy
    ${CMAKE_SOURCE_DIR}/test/unittest_symmetry_memory_policy.c
    ${CMAKE_SOURCE_DIR}/src/symmetry_memory_policy.c)
target_include_directories(unittest_symmetry_memory_policy
    PRIVATE ${CMAKE_SOURCE_DIR}/src/include)
target_link_libraries(unittest_symmetry_memory_policy m)
if(MPI_FOUND)
    target_link_libraries(unittest_symmetry_memory_policy ${MPI_C_LIBRARIES})
endif()
add_test(NAME unittest_symmetry_memory_policy
    COMMAND unittest_symmetry_memory_policy)
set_tests_properties(unittest_symmetry_memory_policy
    PROPERTIES LABELS "unit;symmetry")
if(MPI_FOUND)
    add_hphi_mpi_test(symmetry_memory_policy_mpi min:2)
    set_tests_properties(symmetry_memory_policy_mpi
        PROPERTIES LABELS "symmetry;mpi")
endif()

#
# exitMPI(): the rank-0 diagnostic must survive when every rank aborts.
# Links the real wrapperMPI.c (plus the globals and splash() it references);
# the driver delays rank 0 before it prints and calls exitMPI(), so the test
# fails if the other ranks' MPI_Abort() can kill rank 0 before it has flushed.
#
if(MPI_FOUND)
    add_executable(unittest_exitmpi_abort_grace
        ${CMAKE_SOURCE_DIR}/test/unittest_exitmpi_abort_grace.c
        ${CMAKE_SOURCE_DIR}/src/wrapperMPI.c
        ${CMAKE_SOURCE_DIR}/src/global.c
        ${CMAKE_SOURCE_DIR}/src/splash.c)
    target_include_directories(unittest_exitmpi_abort_grace
        PRIVATE ${CMAKE_SOURCE_DIR}/src/include)
    target_compile_definitions(unittest_exitmpi_abort_grace PRIVATE
        DSFMT_MEXP=19937)
    target_link_libraries(unittest_exitmpi_abort_grace m ${MPI_C_LIBRARIES} ${HPHI_OPENMP_C_LIBRARIES})
    add_hphi_mpi_test(exitmpi_abort_grace_mpi min:2)
    set_tests_properties(exitmpi_abort_grace_mpi
        PROPERTIES LABELS "unit;mpi")
endif()

#
# Lanczos
#
add_hphi_test(lanczos_hubbard_square)
add_hphi_test(lanczos_hubbard_square_calchs2)
add_hphi_test(lanczos_hubbard_square_ncond_calchs2)
add_hphi_test(modpara_parse_validation)
set_tests_properties(modpara_parse_validation
    PROPERTIES LABELS "validation;input")
add_hphi_test(namelist_parse_validation)
set_tests_properties(namelist_parse_validation
    PROPERTIES LABELS "validation;input" TIMEOUT 120)
add_hphi_test(lanczos_hubbard_chain_polarized_calchs2)
add_hphi_mpi_test(tj_sz_output pow:4)
set_tests_properties(tj_sz_output PROPERTIES LABELS "tj;lanczos;validation" TIMEOUT 300)
add_test(NAME lanczos_fermion_sz
    COMMAND sh ${CMAKE_CURRENT_SOURCE_DIR}/run_with_mpi_precheck.sh pow:4
            python3 -B ${CMAKE_CURRENT_SOURCE_DIR}/observable_output.py $<TARGET_FILE:HPhi> fermion_sz)
set_tests_properties(lanczos_fermion_sz PROPERTIES
    LABELS "lanczos;validation" SKIP_RETURN_CODE 77 TIMEOUT 180)
add_hphi_mpi_test(spinless_number_output pow:2)
set_tests_properties(spinless_number_output PROPERTIES LABELS "spinless;lobcg;validation" TIMEOUT 300)
add_hphi_test_with_srcdir(version_option)
add_hphi_test_with_srcdir(dist_archive_failure)
add_test(NAME packaged_tools COMMAND python3 -B ${CMAKE_CURRENT_SOURCE_DIR}/packaged_tools.py)
set_tests_properties(packaged_tools PROPERTIES LABELS "unit;tools")
add_test(NAME tutorial_driver
    COMMAND python3 -B ${CMAKE_CURRENT_SOURCE_DIR}/tutorial_driver.py $<TARGET_FILE:HPhi>)
set_tests_properties(tutorial_driver PROPERTIES LABELS "tools;tutorial" ENVIRONMENT "OMP_NUM_THREADS=1")
add_test(
    NAME version_git_hash
    COMMAND ${CMAKE_SOURCE_DIR}/test/version_git_hash.sh ${CMAKE_SOURCE_DIR} ${CMAKE_COMMAND}
)
add_hphi_test(calchs2_unsupported_reject)
add_hphi_test(threebody_calcmodel_validation)
add_test(NAME fixed_body_green_indices
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/fixed_body_green_indices.py $<TARGET_FILE:HPhi>)
set_tests_properties(fixed_body_green_indices PROPERTIES
    LABELS "correlation;validation" ENVIRONMENT "OMP_NUM_THREADS=1" TIMEOUT 120)
add_hphi_test(lanczos_small_dimension_regression)
add_hphi_test(symmetry_spin_chain_validation)
add_hphi_test(symmetry_spin_chain_standard_generation)
add_hphi_test(symmetry_spinless_fermion_lanczos)
add_hphi_test(symmetry_spinless_fermion_standard_generation)
add_hphi_test(symmetry_hubbard_lanczos)
add_hphi_test(symmetry_hubbard_standard_generation)
add_hphi_test(symmetry_spin_chain_point_group)
add_hphi_test(symmetry_spinless_fermion_point_group)
add_hphi_test(symmetry_hubbard_point_group)
add_hphi_test(symmetry_transsym_metadata)
add_hphi_test(symmetry_sector_manifest)
add_hphi_test(symmetry_general_terms)
set_tests_properties(symmetry_general_terms PROPERTIES LABELS "symmetry;interall")
add_hphi_test(symmetry_correlation)
set_tests_properties(symmetry_correlation PROPERTIES LABELS "symmetry;correlation")
add_hphi_mpi_test(symmetry_correlation_memory_limit exact:4)
set_tests_properties(symmetry_correlation_memory_limit PROPERTIES
    LABELS "symmetry;correlation;memory"
    ENVIRONMENT "HPHI_TEST_MODELS=Spin;HPHI_TEST_LAYOUTS=distributed;HPHI_TEST_PRIMARY_ONLY=1;HPHI_SYMMETRY_MEMORY_LIMIT_BYTES=19550")
add_test(NAME symmetry_spingc_correlation_memory_limit
    COMMAND /bin/sh ${CMAKE_SOURCE_DIR}/test/run_with_mpi_precheck.sh
            exact:4 ${CMAKE_SOURCE_DIR}/test/symmetry_spingc_observables.sh)
set_tests_properties(symmetry_spingc_correlation_memory_limit PROPERTIES
    SKIP_RETURN_CODE 77
    LABELS "symmetry;spingc;correlation;memory"
    ENVIRONMENT "HPHI_TEST_CORRELATION_MEMORY_FAILURE=1;HPHI_SYMMETRY_MEMORY_LIMIT_BYTES=40000")
add_hphi_test(lanczos_kondo_chain)
add_hphi_test(lanczos_spin_kagome)
add_hphi_mpi_test(kondogc_mpi_localspin_reject min:4)
set_tests_properties(kondogc_mpi_localspin_reject PROPERTIES
    LABELS "kondo;mpi;validation")
add_hphi_test(lanczos_spin_calchs_minus1)
add_test(NAME fixed_sector_basis
    COMMAND /bin/sh ${CMAKE_CURRENT_SOURCE_DIR}/run_with_mpi_precheck.sh pow:2
            python3 -B ${CMAKE_CURRENT_SOURCE_DIR}/fixed_sector_mpi.py $<TARGET_FILE:HPhi> basis)
set_tests_properties(fixed_sector_basis PROPERTIES LABELS "basis;spin;spinless"
    ENVIRONMENT "OMP_NUM_THREADS=1" SKIP_RETURN_CODE 77 TIMEOUT 180)
add_hphi_test(symmetry_spin_chain_lanczos)
add_hphi_test(lanczos_spin_ladder_DM)
add_hphi_test(lanczos_genspin_ladder)
add_hphi_test(matvec_csr_equiv)
set_tests_properties(matvec_csr_equiv PROPERTIES LABELS "matvec;lanczos;cg;tpq;fulldiag")
add_hphi_mpi_test(matvec_csr_mpi_fallback exact:4)
set_tests_properties(matvec_csr_mpi_fallback PROPERTIES LABELS "matvec;mpi;lanczos;te;memory" TIMEOUT 600)
add_hphi_mpi_test(matvec_csr_mpi_env exact:4)
set_tests_properties(matvec_csr_mpi_env PROPERTIES LABELS "matvec;mpi;cg;memory" TIMEOUT 120)
add_hphi_test(matvec_csr_mpi_selfcheck)
set_tests_properties(matvec_csr_mpi_selfcheck PROPERTIES LABELS "matvec;lanczos" TIMEOUT 600)
add_hphi_mpi_test(matvec_csr_mpi_selfcheck_np2 exact:2)
set_tests_properties(matvec_csr_mpi_selfcheck_np2 PROPERTIES LABELS "matvec;mpi;lanczos" TIMEOUT 600)
add_hphi_mpi_test(matvec_csr_mpi_onesite_np2 exact:2)
set_tests_properties(matvec_csr_mpi_onesite_np2 PROPERTIES LABELS "matvec;mpi;lanczos" TIMEOUT 600)
add_hphi_mpi_test(matvec_csr_mpi_onesite_np4 exact:4)
set_tests_properties(matvec_csr_mpi_onesite_np4 PROPERTIES LABELS "matvec;mpi;lanczos" TIMEOUT 600)
add_hphi_mpi_test(matvec_csr_mpi_twosite_np8 exact:8)
set_tests_properties(matvec_csr_mpi_twosite_np8 PROPERTIES LABELS "matvec;mpi;lanczos" TIMEOUT 600)
add_hphi_mpi_test(matvec_csr_mpi_equiv exact:4)
set_tests_properties(matvec_csr_mpi_equiv PROPERTIES
    LABELS "matvec;mpi;lanczos;cg;tpq;te;fulldiag" TIMEOUT 1800)
if(USE_SCALAPACK)
  set_property(TEST matvec_csr_mpi_equiv APPEND PROPERTY ENVIRONMENT "HPHI_HAS_SCALAPACK=1")
endif(USE_SCALAPACK)
add_test(NAME spinone_process_summary
    COMMAND /bin/sh ${CMAKE_CURRENT_SOURCE_DIR}/run_with_mpi_precheck.sh pow:3
        python3 ${CMAKE_CURRENT_SOURCE_DIR}/spinone_process_summary.py $<TARGET_FILE:HPhi>)
set_tests_properties(spinone_process_summary PROPERTIES SKIP_RETURN_CODE 77
    LABELS "spin;validation" ENVIRONMENT "OMP_NUM_THREADS=1" TIMEOUT 120)
add_hphi_test(lanczos_hubbardgc_tri)
add_hphi_test(lanczos_hubbardgc_nbody_interall)
add_hphi_test(lanczos_hubbardgc_nbodyg)
add_hphi_test(lanczos_hubbardgc_anomalous_pair)
add_hphi_test(lanczos_hubbard_nbody_interall)
add_hphi_test(lanczos_hubbard_nbodyg)
add_hphi_test(lanczos_kondogc_chain)
add_hphi_test(lanczos_tj_kondo_nbody_interall)
add_hphi_test(lanczos_tj_nconserved_nbodyg)
add_hphi_test(lanczos_spingc_honey)
add_hphi_test(lanczos_spingc_hcor)
add_hphi_test(lanczos_spingc_nbody_interall)
add_hphi_test(lanczos_spingc_nbody_interall_n1)
add_hphi_test(lanczos_spingc_nbodyg)
add_hphi_test(lanczos_spin_nbody_interall)
add_hphi_test(lanczos_spingc_spinone_nbody_interall)
add_hphi_test(lanczos_spingc_spinone_nbodyg)
add_hphi_test(lanczos_spin_spinone_nbody_interall)
add_hphi_test(lanczos_spin_spinone_nbodyg)
add_hphi_test(fulldiag_spin_spinone_nbodyg)
add_hphi_test(nbody_spingc_spinone_validation)
add_hphi_test(lanczos_genspingc_ladder)
add_hphi_test(lanczos_tjgc_dimension)
add_hphi_test(lanczos_tjgc_exchange)
add_hphi_test(nbody_interall_validation)
add_hphi_test(nbodyg_validation)
add_hphi_test(nbody_hubbardgc_validation)
add_hphi_test(anomalous_hubbardgc_validation)
add_hphi_test(nbody_hubbard_validation)
add_hphi_test(nbody_tj_kondo_validation)
add_hphi_test_with_srcdir(lanczos_spinless)
add_hphi_test_with_srcdir(lanczos_spinless_GC)
add_hphi_test_with_srcdir(lanczos_spinless_nbody_interall)
add_hphi_test_with_srcdir(lanczos_spinless_nbodyg)
add_hphi_test_with_srcdir(nbody_spinless_validation)
add_hphi_test_with_srcdir(spinless_interall_diagonal)
add_test(NAME spinless_ising_diagonal_errors
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/spinless_ising_diagonal_errors.py $<TARGET_FILE:HPhi>)
set_tests_properties(spinless_ising_diagonal_errors PROPERTIES
    LABELS "spinless;spectrum;validation" ENVIRONMENT "OMP_NUM_THREADS=1" TIMEOUT 120)
add_hphi_test(interall_large_input)
# An O(N^2) InterAll reader takes minutes on this input; the indexed one, seconds.
set_tests_properties(interall_large_input PROPERTIES
    LABELS "interall;validation" TIMEOUT 120 ENVIRONMENT "OMP_NUM_THREADS=1")
add_hphi_test(fulldiag_spinless)
add_hphi_test(fulldiag_spinless_backends)
set_tests_properties(fulldiag_spinless_backends PROPERTIES
    LABELS "fulldiag;spinless" TIMEOUT 300)
if(USE_SCALAPACK)
    set_property(TEST fulldiag_spinless_backends APPEND PROPERTY
        ENVIRONMENT "HPHI_HAS_SCALAPACK=1")
endif()
if(ELPA_FOUND)
    set_property(TEST fulldiag_spinless_backends APPEND PROPERTY
        ENVIRONMENT "HPHI_HAS_ELPA=1")
endif()
# Validation launches Python directly: missing backends must fail before MPI.
add_hphi_test(fulldiag_backend_requirements)
set_tests_properties(fulldiag_backend_requirements PROPERTIES
    LABELS "fulldiag;validation" TIMEOUT 60)
add_hphi_test_with_srcdir(lanczos_spinless_calchs0)
add_test(NAME spinless_interall_scope
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/spinless_interall_scope.py $<TARGET_FILE:HPhi>)
set_tests_properties(spinless_interall_scope PROPERTIES
    LABELS "spinless;interall;validation" ENVIRONMENT "OMP_NUM_THREADS=1" TIMEOUT 120)
add_hphi_test_with_srcdir(spinless_onebody_sigma_validation)
add_hphi_test_with_srcdir(spinless_onebody_offdiag_compare)
add_hphi_test_with_srcdir(green_output_format)
add_hphi_test_with_srcdir(check_expec_local_calls)
add_hphi_test(lanczos_hubbard_square_restart)
add_hphi_test(lanczos_kondo_chain_restart)
add_hphi_test(lanczos_spin_kagome_restart)
add_hphi_test(lanczos_genspin_ladder_restart)
add_hphi_test(lanczos_restart_env_guard)
set_tests_properties(lanczos_restart_env_guard PROPERTIES
    LABELS "lanczos;restart;validation" TIMEOUT 600)
add_hphi_test(lanczos_restart_tm_sequence)
set_tests_properties(lanczos_restart_tm_sequence PROPERTIES
    LABELS "lanczos;restart;validation" TIMEOUT 600
    ENVIRONMENT "OMP_NUM_THREADS=1")

# Lanczos test labels
set_tests_properties(
    lanczos_hubbard_square lanczos_hubbardgc_tri
    lanczos_hubbardgc_nbody_interall lanczos_hubbardgc_nbodyg
    lanczos_hubbard_nbody_interall lanczos_hubbard_nbodyg
    lanczos_hubbard_square_restart
    lanczos_hubbard_square_calchs2 lanczos_hubbard_square_ncond_calchs2
    lanczos_hubbard_chain_polarized_calchs2
    PROPERTIES LABELS "lanczos;hubbard")
set_tests_properties(
    lanczos_hubbardgc_anomalous_pair
    PROPERTIES LABELS "lanczos;fulldiag;te;hubbard;anomalous")
set_tests_properties(
    version_option version_git_hash dist_archive_failure
    PROPERTIES LABELS "validation;input")
set_tests_properties(
    calchs2_unsupported_reject
    PROPERTIES LABELS "lanczos;hubbard;validation")
set_tests_properties(
    threebody_calcmodel_validation
    PROPERTIES LABELS "lanczos;spin;validation")
set_tests_properties(
    lanczos_small_dimension_regression
    PROPERTIES LABELS "lanczos;spin;validation")
set_tests_properties(
    symmetry_spin_chain_validation
    PROPERTIES LABELS "symmetry;spin;validation")
set_tests_properties(
    symmetry_spin_chain_standard_generation
    PROPERTIES LABELS "symmetry;spin;standard")
set_tests_properties(
    symmetry_spinless_fermion_lanczos
    PROPERTIES LABELS "symmetry;spinless;lanczos")
set_tests_properties(
    symmetry_spinless_fermion_standard_generation
    PROPERTIES LABELS "symmetry;spinless;standard")
set_tests_properties(
    symmetry_hubbard_lanczos
    PROPERTIES LABELS "symmetry;hubbard;lanczos;validation")
set_tests_properties(
    symmetry_hubbard_standard_generation
    PROPERTIES LABELS "symmetry;hubbard;standard")
set_tests_properties(
    lanczos_kondo_chain lanczos_kondogc_chain
    lanczos_kondo_chain_restart
    PROPERTIES LABELS "lanczos;kondo")
set_tests_properties(
    lanczos_spin_kagome lanczos_spin_ladder_DM
    lanczos_spin_calchs_minus1
    lanczos_spingc_honey lanczos_spingc_hcor
    lanczos_spingc_nbodyg
    lanczos_spin_nbody_interall
    lanczos_spin_kagome_restart
    PROPERTIES LABELS "lanczos;spin")
set_tests_properties(
    symmetry_spin_chain_lanczos
    PROPERTIES LABELS "symmetry;spin;lanczos")
set_tests_properties(
    symmetry_spin_chain_point_group symmetry_spinless_fermion_point_group
    symmetry_hubbard_point_group
    PROPERTIES LABELS "symmetry;pointgroup")
set_tests_properties(
    symmetry_transsym_metadata symmetry_sector_manifest
    PROPERTIES LABELS "symmetry;validation")
set_tests_properties(
    lanczos_genspin_ladder lanczos_genspingc_ladder
    lanczos_genspin_ladder_restart
    PROPERTIES LABELS "lanczos;genspin")
set_tests_properties(
    lanczos_tjgc_dimension lanczos_tjgc_exchange
    PROPERTIES LABELS "lanczos;tjgc")
set_tests_properties(
    lanczos_tj_kondo_nbody_interall
    PROPERTIES LABELS "lanczos;tj;tjgc;kondo;nbody")
set_tests_properties(
    lanczos_tj_nconserved_nbodyg
    PROPERTIES LABELS "lanczos;tj;nbody")
set_tests_properties(
    lanczos_spinless lanczos_spinless_GC lanczos_spinless_calchs0
    PROPERTIES LABELS "lanczos;spinless")
set_tests_properties(
    lanczos_spinless_nbody_interall lanczos_spinless_nbodyg
    PROPERTIES LABELS "lanczos;spinless;nbody")
set_tests_properties(
    nbodyg_validation
    PROPERTIES LABELS "spin;validation;nbody")
set_tests_properties(
    nbody_spingc_spinone_validation
    PROPERTIES LABELS "spinone;genspin;validation;nbody")
set_tests_properties(
    nbody_hubbardgc_validation nbody_hubbard_validation
    PROPERTIES LABELS "hubbard;validation;nbody")
set_tests_properties(
    anomalous_hubbardgc_validation
    PROPERTIES LABELS "hubbard;validation;anomalous")
set_tests_properties(
    nbody_tj_kondo_validation
    PROPERTIES LABELS "tj;tjgc;kondo;validation;nbody")
set_tests_properties(
    nbody_spinless_validation
    PROPERTIES LABELS "spinless;validation;nbody")
set_tests_properties(
    lanczos_spingc_spinone_nbody_interall
    lanczos_spin_spinone_nbody_interall
    PROPERTIES LABELS "lanczos;genspin;spinone;nbody")
set_tests_properties(
    lanczos_spingc_spinone_nbodyg
    lanczos_spin_spinone_nbodyg
    PROPERTIES LABELS "lanczos;genspin;spinone;nbody")
set_tests_properties(
    fulldiag_spin_spinone_nbodyg
    PROPERTIES LABELS "fulldiag;genspin;spinone;nbody")
set_tests_properties(
    spinless_onebody_sigma_validation
    PROPERTIES LABELS "spinless;validation")
set_tests_properties(
    spinless_onebody_offdiag_compare
    PROPERTIES LABELS "spinless;validation;onebody")
set_tests_properties(
    green_output_format
    PROPERTIES LABELS "tpq;te;fulldiag;green;validation")

#
# LOBCG
#
add_hphi_test(lobcg_hubbard_square)
add_hphi_test(lobcg_hubbard_szunconserv)
add_hphi_test(lobcg_kondo_chain)

# Small canonical Kondo basis oracle. It calls no MPI functions and runs
# directly, even in jobs where MPIRUN requests multiple ranks.
add_executable(unittest_kondo_basis unit/kondo_basis_check.c
    ${CMAKE_SOURCE_DIR}/src/sz.c
    ${CMAKE_SOURCE_DIR}/src/bitcalc.c
    ${CMAKE_SOURCE_DIR}/src/common/setmemory.c
    ${CMAKE_SOURCE_DIR}/src/global.c
    ${CMAKE_SOURCE_DIR}/src/log.c
    ${CMAKE_SOURCE_DIR}/src/FileIO.c
    ${CMAKE_SOURCE_DIR}/src/ErrorMessage.c
    ${CMAKE_SOURCE_DIR}/src/LogMessage.c
    ${CMAKE_SOURCE_DIR}/src/ProgressMessage.c
    ${CMAKE_SOURCE_DIR}/src/wrapperMPI.c
    ${CMAKE_SOURCE_DIR}/src/splash.c)
target_include_directories(unittest_kondo_basis PRIVATE ${CMAKE_SOURCE_DIR}/src/include)
target_compile_definitions(unittest_kondo_basis PRIVATE DSFMT_MEXP=19937)
target_link_libraries(unittest_kondo_basis m ${HPHI_OPENMP_C_LIBRARIES})
if(MPI_FOUND)
    target_link_libraries(unittest_kondo_basis ${MPI_C_LIBRARIES})
endif()
add_test(NAME unittest_kondo_basis COMMAND unittest_kondo_basis)
set_tests_properties(unittest_kondo_basis PROPERTIES LABELS "unit;kondo" TIMEOUT 60)

# Arbitrary local-spin placements run serially even in MPI CI jobs.
add_hphi_test(kondo_basis_bounds)
set_tests_properties(kondo_basis_bounds PROPERTIES LABELS "validation;kondo" TIMEOUT 300)
if(MPI_FOUND)
    add_hphi_mpi_test(kondo_basis_bounds_mpi pow:4)
    set_tests_properties(kondo_basis_bounds_mpi PROPERTIES LABELS "validation;kondo;mpi" TIMEOUT 300)
    add_hphi_mpi_test(kondo_mpi_dimension pow:4)
    set_tests_properties(kondo_mpi_dimension PROPERTIES LABELS "validation;kondo;mpi" TIMEOUT 300)
endif()
add_hphi_test(lobcg_spin_kagome)
add_hphi_test(symmetry_spin_chain_lobcg)
add_hphi_test(symmetry_spin_chain_lobcg_preconditioner)
if(MPI_FOUND)
    set_tests_properties(symmetry_spin_chain_lobcg_preconditioner
        PROPERTIES ENVIRONMENT "HPHI_TEST_MPI_ENABLED=1")
else()
    set_tests_properties(symmetry_spin_chain_lobcg_preconditioner
        PROPERTIES ENVIRONMENT "HPHI_TEST_MPI_ENABLED=0")
endif()
add_hphi_test(lobcg_genspin_ladder)
add_hphi_test(lobcg_hubbardgc_tri)
add_hphi_test(lobcg_kondogc_chain)
add_hphi_test(lobcg_spingc_honey)
add_hphi_test(lobcg_spingc_Sy)
add_hphi_test(lobcg_spingc_hcor)
add_hphi_test(lobcg_spingc_6body)
add_hphi_test(lobcg_genspingc_ladder)
add_hphi_test_with_srcdir(lobcg_spinless)
add_hphi_test_with_srcdir(lobcg_spinless_GC)
add_hphi_test(lobcg_hubbard_square_restart)
add_hphi_test(lobcg_kondo_chain_restart)
add_hphi_test(lobcg_spin_kagome_restart)
add_hphi_test(lobcg_genspin_ladder_restart)

# LOBCG test labels
set_tests_properties(
    lobcg_hubbard_square lobcg_hubbard_szunconserv lobcg_hubbardgc_tri
    lobcg_hubbard_square_restart
    PROPERTIES LABELS "lobcg;hubbard")
set_tests_properties(
    lobcg_kondo_chain lobcg_kondogc_chain
    lobcg_kondo_chain_restart
    PROPERTIES LABELS "lobcg;kondo")
set_tests_properties(
    lobcg_spin_kagome lobcg_spingc_honey lobcg_spingc_Sy
    lobcg_spingc_hcor lobcg_spingc_6body
    lobcg_spin_kagome_restart
    PROPERTIES LABELS "lobcg;spin")
set_tests_properties(
    symmetry_spin_chain_lobcg symmetry_spin_chain_lobcg_preconditioner
    PROPERTIES LABELS "symmetry;spin;lobcg")
set_tests_properties(
    lobcg_genspin_ladder lobcg_genspingc_ladder
    lobcg_genspin_ladder_restart
    PROPERTIES LABELS "lobcg;genspin")
set_tests_properties(
    lobcg_spinless lobcg_spinless_GC
    PROPERTIES LABELS "lobcg;spinless")

#
# Full Diag
#
add_hphi_test(fulldiag_hubbard_chain)
add_hphi_test_with_srcdir(fulldiag_eigenvector_output)
add_hphi_test(fulldiag_solver_keyword)
if(USE_SCALAPACK)
  set_property(TEST fulldiag_solver_keyword APPEND PROPERTY ENVIRONMENT "HPHI_HAS_SCALAPACK=1")
endif(USE_SCALAPACK)
if(USE_ELPA)
  set_property(TEST fulldiag_solver_keyword APPEND PROPERTY ENVIRONMENT "HPHI_HAS_ELPA=1")
endif(USE_ELPA)
add_test(
    NAME fulldiag_Hamiltonian_IO
    COMMAND ${CMAKE_SOURCE_DIR}/test/fulldiag_ham_io.sh
)
foreach(output_test IN ITEMS fulldiag_raw_matrix fulldiag_phys_output)
    add_test(NAME ${output_test}
        COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/${output_test}.py $<TARGET_FILE:HPhi>)
    set_tests_properties(${output_test} PROPERTIES LABELS "fulldiag;validation")
    if(USE_SCALAPACK)
        add_test(NAME ${output_test}_scalapack
            COMMAND /bin/sh ${CMAKE_CURRENT_SOURCE_DIR}/run_with_mpi_precheck.sh exact:2
                    python3 ${CMAKE_CURRENT_SOURCE_DIR}/${output_test}.py $<TARGET_FILE:HPhi> --scalapack)
        set_tests_properties(${output_test}_scalapack PROPERTIES
            LABELS "fulldiag;scalapack;validation" SKIP_RETURN_CODE 77)
    endif()
endforeach()
add_hphi_test(fulldiag_kondo_chain)
add_hphi_test(kondo_nconserved_dimension)
add_hphi_test(fulldiag_kondo_nconserved_layout)
add_hphi_test(fulldiag_spin_tri)
add_hphi_test(fulldiag_genspin_ladder)
add_hphi_test(fulldiag_hubbardgc_tri)
add_hphi_test(fulldiag_hubbardgc_nbody_interall)
add_hphi_test(fulldiag_hubbard_nbody_interall)
add_hphi_test(fulldiag_tj_calchs1)
add_hphi_test(fulldiag_tj_kondo_nbody_interall)
add_hphi_test(fulldiag_kondogc_chain)
add_hphi_test(fulldiag_spingc_tri)
add_hphi_test(fulldiag_spingc_nbody_interall_compare)
add_hphi_test(fulldiag_genspingc_ladder)
add_hphi_test(fulldiag_spingc_gamma)
add_hphi_test(fulldiag_spingc_pairlift)

# Full diag test labels
set_tests_properties(
    fulldiag_hubbard_chain fulldiag_hubbardgc_tri fulldiag_Hamiltonian_IO
    fulldiag_hubbardgc_nbody_interall
    fulldiag_hubbard_nbody_interall
    PROPERTIES LABELS "fulldiag;hubbard")
set_tests_properties(
    fulldiag_eigenvector_output
    PROPERTIES LABELS "fulldiag;spin;eigenvector")
set_tests_properties(
    fulldiag_kondo_chain fulldiag_kondogc_chain
    PROPERTIES LABELS "fulldiag;kondo")
set_tests_properties(
    kondo_nconserved_dimension fulldiag_kondo_nconserved_layout
    PROPERTIES LABELS "fulldiag;kondo;validation")
set_tests_properties(
    fulldiag_tj_calchs1
    PROPERTIES LABELS "fulldiag;tj")
set_tests_properties(
    fulldiag_tj_kondo_nbody_interall
    PROPERTIES LABELS "fulldiag;tj;tjgc;kondo;nbody")
set_tests_properties(
    fulldiag_spin_tri fulldiag_spingc_tri fulldiag_spingc_gamma
    fulldiag_spingc_pairlift
    PROPERTIES LABELS "fulldiag;spin")
set_tests_properties(
    fulldiag_genspin_ladder fulldiag_genspingc_ladder
    PROPERTIES LABELS "fulldiag;genspin")

#
# Spectrum
#
add_hphi_test(spectrum_hubbard_square)
add_test(NAME spectrum_spin_half_flip
    COMMAND /bin/sh ${CMAKE_CURRENT_SOURCE_DIR}/run_with_mpi_precheck.sh pow:2
            python3 -B ${CMAKE_CURRENT_SOURCE_DIR}/fixed_sector_mpi.py $<TARGET_FILE:HPhi> 2)
add_test(NAME spectrum_spinone_flip
    COMMAND /bin/sh ${CMAKE_CURRENT_SOURCE_DIR}/run_with_mpi_precheck.sh pow:3
            python3 -B ${CMAKE_CURRENT_SOURCE_DIR}/fixed_sector_mpi.py $<TARGET_FILE:HPhi> 3)
set_tests_properties(spectrum_spin_half_flip spectrum_spinone_flip PROPERTIES LABELS "spin;spectrum"
    ENVIRONMENT "OMP_NUM_THREADS=1" SKIP_RETURN_CODE 77 TIMEOUT 120)
add_hphi_test(spectrum_kondo_chain)
add_hphi_test(spectrum_spin_kagome)
add_test(NAME spectrum_fulldiag_frequency
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/spectrum_fulldiag_frequency.py $<TARGET_FILE:HPhi>)
set_tests_properties(spectrum_fulldiag_frequency PROPERTIES
    LABELS "spectrum;fulldiag" ENVIRONMENT "OMP_NUM_THREADS=1" TIMEOUT 120)
add_hphi_test(spectrum_genspin_ladder)
add_hphi_test(spectrum_hubbardgc_tri)
add_hphi_test(spectrum_kondogc_chain)
add_hphi_test(spectrum_spingc_honey)
add_hphi_test_with_srcdir(spectrum_spinless_chain)
add_test(NAME spectrum_spinless_pair
    COMMAND /bin/sh ${CMAKE_CURRENT_SOURCE_DIR}/run_with_mpi_precheck.sh pow:2
            python3 ${CMAKE_CURRENT_SOURCE_DIR}/spectrum_spinless_pair.py $<TARGET_FILE:HPhi>)
set_tests_properties(spectrum_spinless_pair PROPERTIES
    LABELS "spinless;spectrum" ENVIRONMENT "OMP_NUM_THREADS=1" SKIP_RETURN_CODE 77 TIMEOUT 120)

# Off-diagonal dynamical Green function (bra excitation)
add_hphi_test(spectrum_hubbard_offdiag_single)
add_hphi_test(spectrum_hubbard_offdiag_pair_density)
add_test(NAME spectrum_hubbard_pair_direction
    COMMAND sh ${CMAKE_CURRENT_SOURCE_DIR}/run_with_mpi_precheck.sh pow:4
            python3 ${CMAKE_CURRENT_SOURCE_DIR}/spectrum_hubbard_pair_direction.py $<TARGET_FILE:HPhi>)
set_tests_properties(spectrum_hubbard_pair_direction PROPERTIES
    LABELS "spectrum;hubbard" SKIP_RETURN_CODE 77 TIMEOUT 180)
add_test(NAME spectrum_nconserved_mixed
    COMMAND sh ${CMAKE_CURRENT_SOURCE_DIR}/run_with_mpi_precheck.sh pow:4
            python3 -B ${CMAKE_CURRENT_SOURCE_DIR}/spectrum_nconserved_mixed.py $<TARGET_FILE:HPhi>)
set_tests_properties(spectrum_nconserved_mixed PROPERTIES
    LABELS "spectrum;hubbard;offdiag" SKIP_RETURN_CODE 77 TIMEOUT 180)
add_hphi_test(spectrum_spin_offdiag_szsz)
add_hphi_test(spectrum_spingc_offdiag_szsz)
add_hphi_test(spectrum_offdiag_invalid_reject)
add_hphi_test(spectrum_bicg_nonconvergence_reject)
add_test(NAME spectrum_bicg_coefficient_replay
    COMMAND python3 -B ${CMAKE_CURRENT_SOURCE_DIR}/spectrum_bicg_coefficient_replay.py $<TARGET_FILE:HPhi>)
set_tests_properties(spectrum_bicg_coefficient_replay PROPERTIES
    LABELS "spectrum;hubbard;restart" ENVIRONMENT "OMP_NUM_THREADS=1" TIMEOUT 120)
add_test(NAME spectrum_ss_spin_chain
    COMMAND python3 -B ${CMAKE_CURRENT_SOURCE_DIR}/spectrum_ss_spin_chain.py $<TARGET_FILE:HPhi>)
set_tests_properties(spectrum_ss_spin_chain PROPERTIES
    LABELS "spectrum;spin" ENVIRONMENT "OMP_NUM_THREADS=1" TIMEOUT 300)
# S = 1/2 models: skipped unless the number of the processes is a power of two
add_test(NAME spectrum_kpm_spin_chain
    COMMAND /bin/sh ${CMAKE_CURRENT_SOURCE_DIR}/run_with_mpi_precheck.sh pow:2
            python3 -B ${CMAKE_CURRENT_SOURCE_DIR}/spectrum_kpm_spin_chain.py $<TARGET_FILE:HPhi>)
set_tests_properties(spectrum_kpm_spin_chain PROPERTIES
    LABELS "spectrum;spin" ENVIRONMENT "OMP_NUM_THREADS=1" SKIP_RETURN_CODE 77 TIMEOUT 1200)
# Shifted block BiCG method (S = 1/2 models: a power of two processes; the part
# with the Hubbard model runs on 1 or 4 processes)
add_test(NAME spectrum_block
    COMMAND /bin/sh ${CMAKE_CURRENT_SOURCE_DIR}/run_with_mpi_precheck.sh pow:2
            python3 -B ${CMAKE_CURRENT_SOURCE_DIR}/spectrum_block.py $<TARGET_FILE:HPhi>)
set_tests_properties(spectrum_block PROPERTIES
    LABELS "spectrum;spin" ENVIRONMENT "OMP_NUM_THREADS=1" SKIP_RETURN_CODE 77 TIMEOUT 1200)
# Real-time evolution by the Krylov subspace method (S = 1/2 model: a power of
# two processes; the parts with the Hubbard model run on 1 or 4 processes)
add_test(NAME te_krylov
    COMMAND /bin/sh ${CMAKE_CURRENT_SOURCE_DIR}/run_with_mpi_precheck.sh pow:2
            python3 -B ${CMAKE_CURRENT_SOURCE_DIR}/te_krylov.py $<TARGET_FILE:HPhi>)
set_tests_properties(te_krylov PROPERTIES
    LABELS "te;spin;hubbard;restart" ENVIRONMENT "OMP_NUM_THREADS=1" SKIP_RETURN_CODE 77 TIMEOUT 1200)
# The tests of the time evolution in a symmetry sector, with TEKrylovDim > 0
add_test(NAME te_krylov_sector
    COMMAND python3 -B ${CMAKE_CURRENT_SOURCE_DIR}/te_krylov_sector.py $<TARGET_FILE:HPhi>)
set_tests_properties(te_krylov_sector PROPERTIES
    LABELS "te;symmetry" ENVIRONMENT "OMP_NUM_THREADS=1" TIMEOUT 1200)
add_hphi_test(spectrum_loop_multiop_reader_validation)
add_test(NAME spectrum_finite_t_tool
    COMMAND python3 -B ${CMAKE_CURRENT_SOURCE_DIR}/spectrum_finite_t_tool.py $<TARGET_FILE:HPhi>)
set_tests_properties(spectrum_finite_t_tool PROPERTIES
    LABELS "spectrum;hubbard" ENVIRONMENT "OMP_NUM_THREADS=1" TIMEOUT 120)
add_hphi_test(spectrum_hubbard_nconserved_calchs2_boundary)
add_hphi_test_with_srcdir(spectrum_hubbardgc_pair_multibra_project)

# Spectrum test labels
set_tests_properties(
    spectrum_hubbard_square spectrum_hubbardgc_tri
    PROPERTIES LABELS "spectrum;hubbard")
set_tests_properties(
    spectrum_hubbard_offdiag_single spectrum_hubbard_offdiag_pair_density
    PROPERTIES LABELS "spectrum;hubbard;offdiag")
set_tests_properties(
    spectrum_spin_offdiag_szsz spectrum_spingc_offdiag_szsz
    PROPERTIES LABELS "spectrum;spin;offdiag")
set_tests_properties(
    spectrum_offdiag_invalid_reject
    PROPERTIES LABELS "spectrum;offdiag;validation")
set_tests_properties(
    spectrum_bicg_nonconvergence_reject
    PROPERTIES LABELS "spectrum;hubbard;offdiag;validation")
set_tests_properties(
    spectrum_loop_multiop_reader_validation
    PROPERTIES LABELS "spectrum;hubbard;validation")
set_tests_properties(
    spectrum_hubbard_nconserved_calchs2_boundary
    PROPERTIES LABELS "spectrum;hubbard;offdiag;validation")

# Unit test: off-diagonal excitation sector-shift truth table
add_executable(unittest_excitation_sector_shift
    ${CMAKE_SOURCE_DIR}/test/unittest_excitation_sector_shift.c
    ${CMAKE_SOURCE_DIR}/src/ExcitationSectorShift.c)
target_include_directories(unittest_excitation_sector_shift
    PRIVATE ${CMAKE_SOURCE_DIR}/src/include)
target_compile_definitions(unittest_excitation_sector_shift PRIVATE DSFMT_MEXP=19937)
add_test(NAME unittest_excitation_sector_shift
    COMMAND unittest_excitation_sector_shift)
set_tests_properties(unittest_excitation_sector_shift
    PROPERTIES LABELS "unit;offdiag")

# Unit test: zero-size 2d/3d setmemory allocations
add_executable(unittest_setmemory_zero_size_common
    ${CMAKE_SOURCE_DIR}/test/unittest_setmemory_zero_size.c
    ${CMAKE_SOURCE_DIR}/src/common/setmemory.c)
target_include_directories(unittest_setmemory_zero_size_common
    PRIVATE ${CMAKE_SOURCE_DIR}/src/common)
add_test(NAME unittest_setmemory_zero_size_common
    COMMAND unittest_setmemory_zero_size_common)
set_tests_properties(unittest_setmemory_zero_size_common
    PROPERTIES LABELS "unit;setmemory")

# Unit test: ExpecMode 2 trace-kernel mapping-probe extraction (phase 3b Task 2)
# and the ONEBODY streaming kernel (phase 3b Task 3). Serial, no MPI: GC
# models only (HubbardGC n=256, SpinGC-half n=16), so the bare-bit basis needs
# no list_1/list_2 and this runs as a plain executable in BOTH the MPI and
# non-MPI builds (registered here, outside if(MPI_FOUND)).
# Links only the real sources in the extraction closure -- expec_trace.c (the
# drivers, plus, since Task 3, TraceStreamOneBody() and the ONEBODY output
# phase), the two Core files (the co-located *_TraceProbe adapters + element
# functions), rearray_interactions.c (the REAL two-body reordering, its own TU
# precisely so this test does not need a drift-prone copy), bitcalc.c
# (GetSplitBitByModel/GetOffComp/SgnBit), global.c (which provides the
# list_1/Tpow globals plus `myrank` and stdoutMPI), and ErrorMessage.c (the
# cErr* strings bitcalc references). Task 3 added wrapperMPI.c/FileIO.c/
# green_output.c/splash.c to this list: expec_trace.c's
# (never-called-by-this-test) output phase now references
# childfopenMPI()/GreenOutput*() symbols, so the TU needs them at LINK time
# even though the test only exercises TraceStreamOneBody() (pure buffer
# fill, no I/O) and TraceBuildPlan(), never expec_trace_owned_states()
# itself; splash.c is transitively required because wrapperMPI.c's
# (likewise never-called) InitializeMPI() references splash(). The
# MPI-heavy element libraries are still NOT pulled in.
add_executable(expec_trace_map_check unit/expec_trace_map_check.c
    ${CMAKE_SOURCE_DIR}/src/expec_trace.c
    ${CMAKE_SOURCE_DIR}/src/mltplyHubbardCore.c
    ${CMAKE_SOURCE_DIR}/src/mltplySpinCore.c
    ${CMAKE_SOURCE_DIR}/src/rearray_interactions.c
    ${CMAKE_SOURCE_DIR}/src/bitcalc.c
    ${CMAKE_SOURCE_DIR}/src/global.c
    ${CMAKE_SOURCE_DIR}/src/ErrorMessage.c
    ${CMAKE_SOURCE_DIR}/src/wrapperMPI.c
    ${CMAKE_SOURCE_DIR}/src/FileIO.c
    ${CMAKE_SOURCE_DIR}/src/green_output.c
    ${CMAKE_SOURCE_DIR}/src/splash.c)
target_include_directories(expec_trace_map_check PRIVATE
    ${CMAKE_SOURCE_DIR}/src/include)
target_compile_definitions(expec_trace_map_check PRIVATE DSFMT_MEXP=19937)
target_link_libraries(expec_trace_map_check m ${HPHI_OPENMP_C_LIBRARIES})
# expec_trace.c's clock_gettime may live in librt on older glibc -- same
# check-and-link as the HPhi target (src/CMakeLists.txt).
include(CheckLibraryExists)
check_library_exists(rt clock_gettime "" HPHI_CLOCK_GETTIME_IN_RT)
if(HPHI_CLOCK_GETTIME_IN_RT)
  target_link_libraries(expec_trace_map_check rt)
endif()
# On an MPI build the top-level add_definitions(-DMPI) makes the linked-in
# src/green_output.c contain real MPI calls (GreenOutputMergePartials()'s
# MPI_Gather/MPI_Bcast), so the MPI libraries must be on this target's link
# line -- same pattern/condition as the green_partial_merge_check target
# below. The test itself stays serial and launcher-free: it never calls
# GreenOutputMergePartials() (nor expec_trace_owned_states(), whose output
# phase is the only expec_trace.c path into green_output.c), so no MPI
# function is ever reached at runtime and MPI_Init is not required.
if(MPI_FOUND)
    target_link_libraries(expec_trace_map_check ${MPI_C_LIBRARIES})
endif(MPI_FOUND)
add_test(NAME expec_trace_map_check COMMAND expec_trace_map_check)
set_tests_properties(expec_trace_map_check
    PROPERTIES LABELS "unit;fulldiag;expecmode")

# Unit test: ExpecMode 2 CSR Hamiltonian collector (phase 3c Task 2). Serial,
# no MPI. Unlike expec_trace_map_check above (which hand-builds a bare-bit GC
# BindStruct), this test's fixtures include CANONICAL list-based models
# (Hubbard/tJ/Kondo half-filled, Spin Sz=0), so it drives HPhi's real setup
# pipeline from StdFace-generated def files: StdFace_main -> ReadDef* ->
# setmem_* -> check -> sz -> diagonalcalc -> makeHam. It therefore links the
# full makeHam() closure + the setup closure + the StdFace library, rather than
# the minimal source set expec_trace_map_check uses. green_output.c is linked
# for the same reason (and needs MPI libs on an MPI build) as that target;
# rt/MPI link conditions are kept identical.
add_executable(expec_trace_ham_check unit/expec_trace_ham_check.c
    ${CMAKE_SOURCE_DIR}/src/expec_trace_ham.c
    # phase 3c Task 5: part 4 drives TraceFinalizeEnergyPlan(), which lives in
    # its own ScaLAPACK-free TU expec_trace_finalize.c (NOT phys_distributed.c,
    # whose _SCALAPACK build compiles the phys_stateparallel orchestrator and
    # would drag in RedistBlockCyclicToStatePanel/matrixscalapack and the
    # phys_distributed_local.c symbols this test does not link). expec_trace.c
    # supplies the plan struct/enum.
    ${CMAKE_SOURCE_DIR}/src/expec_trace_finalize.c
    ${CMAKE_SOURCE_DIR}/src/expec_trace.c
    ${CMAKE_SOURCE_DIR}/src/expec_energy_flct.c
    ${CMAKE_SOURCE_DIR}/src/symmetry_observables.c
    ${CMAKE_SOURCE_DIR}/src/makeHam.c
    ${CMAKE_SOURCE_DIR}/src/nbody_interall.c
    ${CMAKE_SOURCE_DIR}/src/anomalous_pair.c
    ${CMAKE_SOURCE_DIR}/src/mltply.c
    ${CMAKE_SOURCE_DIR}/src/mltply_csr.c
    ${CMAKE_SOURCE_DIR}/src/mltply_csr_mpi.c
    ${CMAKE_SOURCE_DIR}/src/mltplyHubbard.c
    ${CMAKE_SOURCE_DIR}/src/mltplyHubbardCore.c
    ${CMAKE_SOURCE_DIR}/src/mltplySpin.c
    ${CMAKE_SOURCE_DIR}/src/mltplySpinCore.c
    ${CMAKE_SOURCE_DIR}/src/mltplySpinSym.c
    ${CMAKE_SOURCE_DIR}/src/mltplySpinless.c
    ${CMAKE_SOURCE_DIR}/src/mltplyMPIHubbard.c
    ${CMAKE_SOURCE_DIR}/src/mltplyMPIHubbardCore.c
    ${CMAKE_SOURCE_DIR}/src/mltplyMPISpin.c
    ${CMAKE_SOURCE_DIR}/src/mltplyMPISpinCore.c
    ${CMAKE_SOURCE_DIR}/src/mltplyMPISpinlessFermion.c
    ${CMAKE_SOURCE_DIR}/src/mltplyMPIBatched.c
    ${CMAKE_SOURCE_DIR}/src/mpi_partner_basis.c
    ${CMAKE_SOURCE_DIR}/src/mltplyMPIBoost.c
    ${CMAKE_SOURCE_DIR}/src/rearray_interactions.c
    ${CMAKE_SOURCE_DIR}/src/HPhiTrans.c
    ${CMAKE_SOURCE_DIR}/src/bitcalc.c
    ${CMAKE_SOURCE_DIR}/src/check.c
    ${CMAKE_SOURCE_DIR}/src/CheckMPI.c
    ${CMAKE_SOURCE_DIR}/src/diagonalcalc.c
    ${CMAKE_SOURCE_DIR}/src/readdef.c
    ${CMAKE_SOURCE_DIR}/src/symmetry_kondo.c
    ${CMAKE_SOURCE_DIR}/src/version.c
    ${CMAKE_SOURCE_DIR}/src/sz.c
    ${CMAKE_SOURCE_DIR}/src/xsetmem.c
    ${CMAKE_SOURCE_DIR}/src/output.c
    ${CMAKE_SOURCE_DIR}/src/output_list.c
    ${CMAKE_SOURCE_DIR}/src/nbody_correlation.c
    ${CMAKE_SOURCE_DIR}/src/eigenIO.c
    ${CMAKE_SOURCE_DIR}/src/dSFMT.c
    ${CMAKE_SOURCE_DIR}/src/log.c
    ${CMAKE_SOURCE_DIR}/src/struct.c
    ${CMAKE_SOURCE_DIR}/src/global.c
    ${CMAKE_SOURCE_DIR}/src/ErrorMessage.c
    ${CMAKE_SOURCE_DIR}/src/LogMessage.c
    ${CMAKE_SOURCE_DIR}/src/ProgressMessage.c
    ${CMAKE_SOURCE_DIR}/src/wrapperMPI.c
    ${CMAKE_SOURCE_DIR}/src/FileIO.c
    ${CMAKE_SOURCE_DIR}/src/green_output.c
    ${CMAKE_SOURCE_DIR}/src/symmetry_basis.c
    ${CMAKE_SOURCE_DIR}/src/symmetry_basis_io.c
    ${CMAKE_SOURCE_DIR}/src/symmetry_diagonal.c
    ${CMAKE_SOURCE_DIR}/src/symmetry_kondo_terms.c
    ${CMAKE_SOURCE_DIR}/src/symmetry_terms.c
    ${CMAKE_SOURCE_DIR}/src/symmetry_correlation.c
    ${CMAKE_SOURCE_DIR}/src/symmetry_directory.c
    ${CMAKE_SOURCE_DIR}/src/symmetry_distribution.c
    ${CMAKE_SOURCE_DIR}/src/symmetry_matvec_plan.c
    ${CMAKE_SOURCE_DIR}/src/symmetry_memory_policy.c
    ${CMAKE_SOURCE_DIR}/src/symmetry_mpi_exchange.c
    ${CMAKE_SOURCE_DIR}/src/symmetry_state_enumerator.c
    ${CMAKE_SOURCE_DIR}/src/symmetry_vector_halo.c
    ${CMAKE_SOURCE_DIR}/src/splash.c
    ${CMAKE_SOURCE_DIR}/src/time.c
    ${CMAKE_SOURCE_DIR}/src/common/setmemory.c
    ${STDFACE_DIR}/src/ChainLattice.c
    ${STDFACE_DIR}/src/FCOrtho.c
    ${STDFACE_DIR}/src/HoneycombLattice.c
    ${STDFACE_DIR}/src/Kagome.c
    ${STDFACE_DIR}/src/Ladder.c
    ${STDFACE_DIR}/src/Orthorhombic.c
    ${STDFACE_DIR}/src/Pyrochlore.c
    ${STDFACE_DIR}/src/SquareLattice.c
    ${STDFACE_DIR}/src/StdFace_main.c
    ${STDFACE_DIR}/src/StdFace_ModelUtil.c
    ${STDFACE_DIR}/src/TriangularLattice.c
    ${STDFACE_DIR}/src/Wannier90.c)
target_include_directories(expec_trace_ham_check PRIVATE
    ${CMAKE_SOURCE_DIR}/src/include ${STDFACE_DIR})
target_compile_definitions(expec_trace_ham_check PRIVATE DSFMT_MEXP=19937 _HPhi)
target_link_libraries(expec_trace_ham_check m ${HPHI_OPENMP_C_LIBRARIES})
if(HPHI_CLOCK_GETTIME_IN_RT)
  target_link_libraries(expec_trace_ham_check rt)
endif()
if(MPI_FOUND)
    # Under -DMPI the linked-in mltplyMPIBoost.c references zgemm_ (BLAS), so
    # LAPACK must be on this target's link line in an MPI build (it is dead code
    # at runtime here -- the fixtures never reach the Boost path -- but the
    # symbol must resolve). LAPACK_LIBRARIES comes from the top-level
    # find_package(LAPACK), same source the HPhi target links.
    target_link_libraries(expec_trace_ham_check ${MPI_C_LIBRARIES} ${LAPACK_LIBRARIES})
endif(MPI_FOUND)
add_test(NAME expec_trace_ham_check COMMAND expec_trace_ham_check)
set_tests_properties(expec_trace_ham_check
    PROPERTIES LABELS "unit;fulldiag;expecmode")

# phase 3c Task 5: the SAME executable under mpiexec -np 2 exercises part 4's
# rank-synchronized TraceFinalizeEnergyPlan() (rank 1 fails its collect; every
# rank must end demoted). At nproc>=2 the executable skips the single-process
# parts 1-3 and runs only the collective finalize. Registered ONLY on an MPI
# build (the top-level add_definitions(-DMPI) makes the executable MPI-aware);
# wrapped in run_with_mpi_precheck.sh + SKIP_RETURN_CODE 77, matching the
# elpa_* MPI unit tests, so a host without a usable 2-rank launcher skips
# cleanly rather than failing.
if(MPI_FOUND)
    add_test(
        NAME expec_trace_ham_finalize_mpi
        COMMAND /bin/sh ${CMAKE_SOURCE_DIR}/test/run_with_mpi_precheck.sh
                min:2 ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:expec_trace_ham_check>
                ${MPIEXEC_POSTFLAGS}
    )
    set_tests_properties(expec_trace_ham_finalize_mpi
        PROPERTIES SKIP_RETURN_CODE 77 LABELS "unit;fulldiag;expecmode;mpi")
endif(MPI_FOUND)

# TPQ failure propagation and global normalization (including empty ranks).
add_executable(unittest_fulldiag_failure
    ${CMAKE_SOURCE_DIR}/test/unittest_fulldiag_failure.c
    ${CMAKE_SOURCE_DIR}/src/CalcByFullDiag.c
    ${CMAKE_SOURCE_DIR}/src/lapack_diag.c
    ${CMAKE_SOURCE_DIR}/src/global.c
    ${CMAKE_SOURCE_DIR}/src/ProgressMessage.c)
target_include_directories(unittest_fulldiag_failure PRIVATE ${CMAKE_SOURCE_DIR}/src/include)
# Isolate the LAPACK caller for fault injection even in distributed-solver
# builds. MPI stays enabled to exercise collective error propagation.
target_compile_options(unittest_fulldiag_failure PRIVATE -U_SCALAPACK -U_ELPA -U_MAGMA)
if(MPI_FOUND)
    target_link_libraries(unittest_fulldiag_failure ${MPI_C_LIBRARIES})
    add_hphi_mpi_test(unittest_fulldiag_failure_mpi min:2)
    set_tests_properties(unittest_fulldiag_failure_mpi PROPERTIES LABELS "unit;fulldiag;mpi")
endif()
add_test(NAME unittest_fulldiag_failure COMMAND unittest_fulldiag_failure)
set_tests_properties(unittest_fulldiag_failure PROPERTIES LABELS "unit;fulldiag")

add_executable(unittest_tpq_failure
    ${CMAKE_SOURCE_DIR}/test/unittest_tpq_failure.c
    ${CMAKE_SOURCE_DIR}/src/MakeIniVec.c
    ${CMAKE_SOURCE_DIR}/src/FirstMultiply.c
    ${CMAKE_SOURCE_DIR}/src/Multiply.c
    ${CMAKE_SOURCE_DIR}/src/dSFMT.c)
target_include_directories(unittest_tpq_failure PRIVATE ${CMAKE_SOURCE_DIR}/src/include)
target_compile_definitions(unittest_tpq_failure PRIVATE DSFMT_MEXP=19937)
target_link_libraries(unittest_tpq_failure m ${HPHI_OPENMP_C_LIBRARIES})
if(MPI_FOUND)
    target_link_libraries(unittest_tpq_failure ${MPI_C_LIBRARIES})
    add_hphi_mpi_test(unittest_tpq_failure_mpi min:2)
    set_tests_properties(unittest_tpq_failure_mpi PROPERTIES LABELS "unit;tpq;mpi")
endif()
add_test(NAME unittest_tpq_failure COMMAND unittest_tpq_failure)
set_tests_properties(unittest_tpq_failure PROPERTIES LABELS "unit;tpq")
add_test(NAME tpq_random_streams
    COMMAND /bin/sh ${CMAKE_SOURCE_DIR}/test/tpq_random_streams.sh)
set_tests_properties(tpq_random_streams PROPERTIES LABELS "unit;tpq;ctpq" TIMEOUT 300)
if(MPI_FOUND)
    add_hphi_mpi_test(tpq_random_streams_mpi min:2)
    set_tests_properties(tpq_random_streams_mpi PROPERTIES LABELS "unit;tpq;ctpq;mpi" TIMEOUT 300)
endif()
add_hphi_test(tpq_zero_norm)
set_tests_properties(tpq_zero_norm PROPERTIES LABELS "tpq;validation")
add_hphi_test(symmetry_ctpq)
set_tests_properties(symmetry_ctpq PROPERTIES LABELS "symmetry;tpq;ctpq")
add_hphi_test(symmetry_checkpoint)
set_tests_properties(symmetry_checkpoint PROPERTIES LABELS "symmetry;checkpoint")
add_hphi_test(te_contract)
set_tests_properties(te_contract PROPERTIES LABELS "te;validation")
add_hphi_test(te_current_h)
set_tests_properties(te_current_h PROPERTIES LABELS "te;validation" TIMEOUT 300)
add_hphi_test(symmetry_tpq)
set_tests_properties(symmetry_tpq PROPERTIES LABELS "symmetry;tpq")
add_hphi_test(symmetry_fulldiag)
set_tests_properties(symmetry_fulldiag PROPERTIES LABELS "symmetry;fulldiag")
if(USE_SCALAPACK)
    set_property(TEST symmetry_fulldiag APPEND PROPERTY ENVIRONMENT "HPHI_HAS_SCALAPACK=1")
    add_executable(scalapack_failure_check
        ${CMAKE_SOURCE_DIR}/test/unit/scalapack_failure_check.c
        ${CMAKE_SOURCE_DIR}/src/matrixscalapack.c
        ${CMAKE_SOURCE_DIR}/src/global.c)
    target_include_directories(scalapack_failure_check PRIVATE ${CMAKE_SOURCE_DIR}/src/include)
    target_link_libraries(scalapack_failure_check ${SCALAPACK_LIBRARIES}
        ${LAPACK_LIBRARIES} ${MPI_C_LIBRARIES} ${MPI_Fortran_LIBRARIES} ${HPHI_FORTRAN_RUNTIME_LIBRARIES} m)
    add_hphi_mpi_test(scalapack_failure_check min:2)
    set_tests_properties(scalapack_failure_check PROPERTIES LABELS "unit;fulldiag;scalapack;mpi" TIMEOUT 30)
endif()
if(ELPA_FOUND)
    set_property(TEST symmetry_fulldiag APPEND PROPERTY ENVIRONMENT "HPHI_HAS_ELPA=1")
endif()

# Sector FullDiag state/correlation/reuse suites: one shell per suite, the
# CTest name selects its mode.
function(add_sector_fd_test name suite mode)
  add_test(NAME ${name} COMMAND /bin/sh
    ${CMAKE_SOURCE_DIR}/test/${suite}.sh ${mode})
  set_tests_properties(${name} PROPERTIES
    LABELS "symmetry;fulldiag" TIMEOUT 1800)
  if(USE_SCALAPACK)
    set_property(TEST ${name} APPEND PROPERTY ENVIRONMENT "HPHI_HAS_SCALAPACK=1")
  endif()
  if(ELPA_FOUND)
    set_property(TEST ${name} APPEND PROPERTY ENVIRONMENT "HPHI_HAS_ELPA=1")
  endif()
endfunction()
add_sector_fd_test(symmetry_fulldiag_reference symmetry_fulldiag_reference all)
add_sector_fd_test(symmetry_fulldiag_hamiltonian_contract symmetry_fulldiag_hamiltonian contract)
add_sector_fd_test(symmetry_fulldiag_checkpoint_contract symmetry_fulldiag_states checkpoint)
add_sector_fd_test(symmetry_fulldiag_states symmetry_fulldiag_states states)
add_sector_fd_test(symmetry_fulldiag_correlations symmetry_fulldiag_correlations all)
add_sector_fd_test(symmetry_fulldiag_green_failures symmetry_fulldiag_failures green)
set_tests_properties(symmetry_fulldiag_green_failures PROPERTIES TIMEOUT 300)
add_sector_fd_test(symmetry_fulldiag_reuse symmetry_fulldiag_reuse all)
add_sector_fd_test(symmetry_fulldiag_io_failures symmetry_fulldiag_failures io)
set_tests_properties(symmetry_fulldiag_io_failures PROPERTIES TIMEOUT 300)
add_sector_fd_test(symmetry_fulldiag_hamiltonian symmetry_fulldiag_hamiltonian io)
add_sector_fd_test(symmetry_fulldiag_matrix_failures symmetry_fulldiag_failures matrix)
set_tests_properties(symmetry_fulldiag_matrix_failures PROPERTIES TIMEOUT 300)

# Unit test: komega BiCG non-finite guard
add_executable(unittest_komega_bicg_nonfinite
    ${CMAKE_SOURCE_DIR}/test/unittest_komega_bicg_nonfinite.c)
target_include_directories(unittest_komega_bicg_nonfinite
    PRIVATE ${CMAKE_SOURCE_DIR}/src)
target_link_libraries(unittest_komega_bicg_nonfinite komega)
if(MPI_FOUND)
    target_link_libraries(unittest_komega_bicg_nonfinite ${MPI_C_LIBRARIES})
endif(MPI_FOUND)
add_test(NAME unittest_komega_bicg_nonfinite
    # ${MPIRUNFC} is word-split as a launcher prefix; the executable path is
    # passed as a separate argument so that paths with spaces work.
    COMMAND sh -c "exec \$MPIRUNFC \"\$1\""
            _ "$<TARGET_FILE:unittest_komega_bicg_nonfinite>")
set_tests_properties(unittest_komega_bicg_nonfinite
    PROPERTIES LABELS "unit;spectrum")

# Inject a bad stored pi through the bundled Fortran module, without editing Komega.
add_executable(unittest_komega_bicg_shift unittest_komega_bicg_shift.F90)
target_include_directories(unittest_komega_bicg_shift PRIVATE ${CMAKE_BINARY_DIR}/src/komega)
target_link_libraries(unittest_komega_bicg_shift komega)
add_test(NAME unittest_komega_bicg_shift COMMAND unittest_komega_bicg_shift)
set_tests_properties(unittest_komega_bicg_shift PROPERTIES LABELS "unit;komega;spectrum")

# Unit test: komega BiCG guards outside the scalar checks (shadow residual,
# overflow of x, restart data, restart with itermax < iter_old). With MPI the
# faults are injected on the last process only; the timeout catches a process
# leaving the solver alone.
add_executable(unittest_komega_bicg_guards
    ${CMAKE_SOURCE_DIR}/test/unittest_komega_bicg_guards.c)
target_include_directories(unittest_komega_bicg_guards
    PRIVATE ${CMAKE_SOURCE_DIR}/src)
target_link_libraries(unittest_komega_bicg_guards komega m)
if(MPI_FOUND)
    target_link_libraries(unittest_komega_bicg_guards ${MPI_C_LIBRARIES})
endif(MPI_FOUND)
add_test(NAME unittest_komega_bicg_guards
    COMMAND sh -c "exec \$MPIRUNFC \"\$1\""
            _ "$<TARGET_FILE:unittest_komega_bicg_guards>")
set_tests_properties(unittest_komega_bicg_guards
    PROPERTIES LABELS "unit;spectrum" TIMEOUT 120)

# Unit test: converged shifts of komega BiCG stay frozen (issue #450: their pi
# used to overflow at small imaginary parts, also at a restart)
add_executable(unittest_komega_bicg_frozen_shift
    ${CMAKE_SOURCE_DIR}/test/unittest_komega_bicg_frozen_shift.c)
target_include_directories(unittest_komega_bicg_frozen_shift
    PRIVATE ${CMAKE_SOURCE_DIR}/src)
target_link_libraries(unittest_komega_bicg_frozen_shift komega m)
if(MPI_FOUND)
    target_link_libraries(unittest_komega_bicg_frozen_shift ${MPI_C_LIBRARIES})
endif(MPI_FOUND)
add_test(NAME unittest_komega_bicg_frozen_shift
    COMMAND sh -c "exec \$MPIRUNFC \"\$1\""
            _ "$<TARGET_FILE:unittest_komega_bicg_frozen_shift>")
set_tests_properties(unittest_komega_bicg_frozen_shift
    PROPERTIES LABELS "unit;spectrum" TIMEOUT 120)

# Unit test: komega_bicg_getresidual reports "no residual" (DBL_MAX) until a
# residual vector exists, also after a first update that failed
add_executable(unittest_komega_bicg_getresidual
    ${CMAKE_SOURCE_DIR}/test/unittest_komega_bicg_getresidual.c)
target_include_directories(unittest_komega_bicg_getresidual
    PRIVATE ${CMAKE_SOURCE_DIR}/src)
target_link_libraries(unittest_komega_bicg_getresidual komega m)
if(MPI_FOUND)
    target_link_libraries(unittest_komega_bicg_getresidual ${MPI_C_LIBRARIES})
endif(MPI_FOUND)
add_test(NAME unittest_komega_bicg_getresidual
    COMMAND sh -c "exec \$MPIRUNFC \"\$1\""
            _ "$<TARGET_FILE:unittest_komega_bicg_getresidual>")
set_tests_properties(unittest_komega_bicg_getresidual
    PROPERTIES LABELS "unit;spectrum" TIMEOUT 60)

add_executable(unittest_komega_bicg_first_step unittest_komega_bicg_first_step.c)
target_include_directories(unittest_komega_bicg_first_step PRIVATE ${CMAKE_SOURCE_DIR}/src)
target_link_libraries(unittest_komega_bicg_first_step komega m)
if(MPI_FOUND)
    target_link_libraries(unittest_komega_bicg_first_step ${MPI_C_LIBRARIES})
endif()
add_test(NAME unittest_komega_bicg_first_step COMMAND unittest_komega_bicg_first_step)
set_tests_properties(unittest_komega_bicg_first_step PROPERTIES LABELS "unit;spectrum")

# MPI consistency for the off-diagonal spectrum (4-site Hubbard needs np=4)
if(MPI_FOUND)
    add_hphi_mpi_test(spectrum_hubbard_offdiag_single_mpi exact:4)
    set_tests_properties(spectrum_hubbard_offdiag_single_mpi
        PROPERTIES LABELS "spectrum;hubbard;offdiag;mpi")
endif()
set_tests_properties(
    spectrum_kondo_chain spectrum_kondogc_chain
    PROPERTIES LABELS "spectrum;kondo")
set_tests_properties(
    spectrum_spin_kagome spectrum_spingc_honey
    PROPERTIES LABELS "spectrum;spin")
set_tests_properties(
    spectrum_genspin_ladder
    PROPERTIES LABELS "spectrum;genspin")

#
# Time evolution
# Note: te_dc, te_pulse, te_quench depend on te_ac output directory
#
add_hphi_test(te_ac_hubbard_square)
add_hphi_test(te_dc_hubbard_square)
set_tests_properties(te_dc_hubbard_square PROPERTIES DEPENDS te_ac_hubbard_square)
add_hphi_test(te_pulse_hubbard_square)
set_tests_properties(te_pulse_hubbard_square PROPERTIES DEPENDS te_ac_hubbard_square)
add_hphi_test(te_quench_hubbard_square)
set_tests_properties(te_quench_hubbard_square PROPERTIES DEPENDS te_ac_hubbard_square)
add_hphi_test_with_srcdir(te_hubbard_chain_interall)
add_hphi_test_with_srcdir(te_hubbard_chain_interall_diagonal)
add_hphi_test_with_srcdir(te_spin_chain_interall)
add_hphi_test_with_srcdir(te_kondo_chain_interall)
add_hphi_test_with_srcdir(te_small_lanczos_max)
add_hphi_test_with_srcdir(te_spinless_diagonal_reject)

# Time evolution test labels
set_tests_properties(
    te_ac_hubbard_square te_dc_hubbard_square
    te_pulse_hubbard_square te_quench_hubbard_square
    te_hubbard_chain_interall te_hubbard_chain_interall_diagonal
    PROPERTIES LABELS "te;hubbard")
set_tests_properties(
    te_spin_chain_interall
    PROPERTIES LABELS "te;spin")
set_tests_properties(
    te_kondo_chain_interall
    PROPERTIES LABELS "te;kondo")
set_tests_properties(
    te_small_lanczos_max
    PROPERTIES LABELS "te;validation")
set_tests_properties(
    te_spinless_diagonal_reject
    PROPERTIES LABELS "te;spinless;validation")

#
# mTPQ
#
add_hphi_test_with_srcdir(tpq_spin_kagome)
add_hphi_test_with_srcdir(tpq_spin_kagome_randomsphere)
add_hphi_test(tpq_small_lanczos_max)
add_hphi_test(tpq_restart_missing_vector_fallback)
add_hphi_test(tpq_legacy_restart)
add_hphi_test(restart_tpq_contract)

set_tests_properties(
    tpq_spin_kagome tpq_spin_kagome_randomsphere
    PROPERTIES LABELS "tpq;spin")
set_tests_properties(
    tpq_small_lanczos_max
    PROPERTIES LABELS "tpq;validation")
set_tests_properties(
    tpq_restart_missing_vector_fallback
    PROPERTIES LABELS "tpq;ctpq;validation")
set_tests_properties(
    tpq_legacy_restart
    PROPERTIES LABELS "tpq;restart;validation" TIMEOUT 600)
set_tests_properties(restart_tpq_contract
    PROPERTIES LABELS "restart;tpq;validation" TIMEOUT 900)

#
# cTPQ
#
add_hphi_test_with_srcdir(ctpq_spin_kagome)
add_hphi_test_with_srcdir(ctpq_spin_kagome_randomsphere)
add_hphi_test_with_srcdir(read_ctpq_spin_chain)
add_hphi_test(ctpq_invtemp_validation)
add_test(NAME restart_ctpq_contract
    COMMAND /bin/sh ${CMAKE_SOURCE_DIR}/test/restart_tpq_contract.sh ctpq)

set_tests_properties(
    ctpq_spin_kagome ctpq_spin_kagome_randomsphere read_ctpq_spin_chain
    PROPERTIES LABELS "ctpq;spin")
set_tests_properties(
    ctpq_invtemp_validation
    PROPERTIES LABELS "ctpq;validation")
set_tests_properties(restart_ctpq_contract
    PROPERTIES LABELS "restart;tpq;ctpq;validation" TIMEOUT 900)

#
# Three body for spin 1 Heisenberg chain
#
# Regression test for run_with_mpi_precheck.sh itself (no HPhi / MPI launch).
add_hphi_test_with_srcdir(precheck_modes)
set_tests_properties(precheck_modes PROPERTIES LABELS "validation")

add_test(NAME spin_partner_basis_output_comparison
    COMMAND python3 -B ${CMAKE_CURRENT_SOURCE_DIR}/test_compare_spin_partner_basis.py)
set_tests_properties(spin_partner_basis_output_comparison PROPERTIES LABELS "unit;spin")

add_hphi_test(restart_input_validation)
set_tests_properties(
    restart_input_validation
    PROPERTIES LABELS "restart;validation;input")

# spin-1 model: MPI ranks must be a power of 3 (serial run is also allowed).
add_hphi_mpi_test(spinone_matvec_failure pow:3)
set_tests_properties(spinone_matvec_failure PROPERTIES
    LABELS "validation;spin;lobcg;lanczos;tpq" TIMEOUT 120)
add_hphi_mpi_test_with_srcdir(lobcg_spinone_chain_threebody pow:3)
set_tests_properties(
    lobcg_spinone_chain_threebody
    PROPERTIES LABELS "lobcg;threebody")

#
# MPI consistency tests (verify MPI and non-MPI results match)
# These tests require MPI and compare results between MPI and non-MPI runs
# Run with: MPIRUN="mpirun -np 4" ctest -R mpi_consistency
#
if(MPI_FOUND)
    # Reason markers shown in "The following tests did not run:".
    # They are intentionally skipped when MPI preconditions are not met.
    add_test(
        NAME reason_mpi_consistency_requires_MPIRUN_and_np_ge_2
        COMMAND /bin/sh ${CMAKE_SOURCE_DIR}/test/run_with_mpi_precheck.sh
                min:2 ${CMAKE_COMMAND} -E true
    )
    set_tests_properties(
        reason_mpi_consistency_requires_MPIRUN_and_np_ge_2
        PROPERTIES
        SKIP_RETURN_CODE 77
        LABELS "mpi;consistency"
    )
    add_test(
        NAME reason_mpi_batching_requires_MPIRUN_and_np_eq_16
        COMMAND /bin/sh ${CMAKE_SOURCE_DIR}/test/run_with_mpi_precheck.sh
                exact:16 ${CMAKE_COMMAND} -E true
    )
    set_tests_properties(
        reason_mpi_batching_requires_MPIRUN_and_np_eq_16
        PROPERTIES
        SKIP_RETURN_CODE 77
        LABELS "mpi;batching"
    )

    # MPI batching regression tests (MPIdouble path; script skips unless -np 16)
    add_hphi_mpi_test(lanczos_hubbard_mpidouble exact:16)
    add_hphi_mpi_test(lanczos_hubbardgc_mpidouble exact:16)

    add_hphi_mpi_test(mpi_consistency_hubbard min:2)
    add_hphi_mpi_test(mpi_consistency_hubbardgc min:2)
    add_hphi_mpi_test(mpi_consistency_spin min:2)
    add_hphi_mpi_test(mpi_spin_partner_basis exact:4)
    add_hphi_mpi_test(mpi_consistency_spingc min:2)
    add_hphi_mpi_test(mpi_consistency_kondo min:2)
    add_hphi_mpi_test(mpi_consistency_kondo_nconserved_cg exact:4)
    add_hphi_mpi_test(mpi_consistency_te_hubbard min:2)
    add_hphi_mpi_test(mpi_consistency_te_spin min:2)
    add_hphi_mpi_test_with_srcdir(mpi_consistency_spinless min:2)
    add_hphi_mpi_test_with_srcdir(mpi_consistency_spinless_GC min:2)
    add_hphi_mpi_test(mpi_consistency_te_kondo min:2)
    add_hphi_mpi_test_with_srcdir(mpi_consistency_threebody_generalspin exact:3)
    # L=2 HubbardGC: 16 ranks cannot be distributed, so np=4 only.
    add_hphi_mpi_test(mpi_consistency_te_hubbardgc_twobody exact:4)
    add_hphi_mpi_test(mpi_consistency_te_hubbard_twobody min:4)
    add_hphi_mpi_test(mpi_nobatch_equivalence min:4)
    # batched-vs-nobatch equivalence for the paths the base test does not reach:
    # MPIdouble (np=16), HubbardGC off-diagonal InterAll, SpinGC PairLift, Spinless.
    add_hphi_mpi_test(mpi_nobatch_equivalence_mpidouble exact:16)
    add_hphi_mpi_test(mpi_nobatch_equivalence_interall exact:4)
    add_hphi_mpi_test(mpi_nobatch_equivalence_interall_selfterm exact:4)
    add_hphi_mpi_test(mpi_consistency_interall_selfterm exact:4)
    add_hphi_mpi_test(mpi_nobatch_equivalence_pairlift exact:4)
    add_hphi_mpi_test_with_srcdir(mpi_nobatch_equivalence_spinless exact:4)
    add_hphi_mpi_test(mpi_nbody_interall_spingc exact:4)
    add_hphi_mpi_test(mpi_nbodyg_spingc exact:4)
    add_hphi_mpi_test(mpi_nbody_interall_hubbardgc exact:4)
    add_hphi_mpi_test(mpi_nbodyg_hubbardgc exact:4)
    add_hphi_mpi_test(mpi_anomalous_hubbardgc exact:4)
    add_hphi_mpi_test(mpi_nbody_interall_hubbard exact:4)
    add_hphi_mpi_test(mpi_nbodyg_hubbard exact:4)
    add_hphi_mpi_test(mpi_nbody_interall_kondo_nconserved exact:4)
    add_hphi_mpi_test_with_srcdir(mpi_nbody_interall_spinless exact:4)
    add_hphi_mpi_test_with_srcdir(mpi_nbodyg_spinless exact:4)
    add_hphi_mpi_test(mpi_nbody_interall_spin exact:4)
    add_hphi_mpi_test(mpi_nbodyg_spin exact:4)
    add_hphi_mpi_test(mpi_nbody_interall_spingc_spinone exact:3)
    add_hphi_mpi_test(mpi_nbody_interall_spingc_spinone_np9 exact:9)
    add_hphi_mpi_test(mpi_nbodyg_spingc_spinone exact:3)
    add_hphi_mpi_test(mpi_nbodyg_spingc_spinone_np9 exact:9)
    add_hphi_mpi_test(mpi_nbody_interall_spin_spinone exact:3)
    add_hphi_mpi_test(mpi_nbody_interall_spin_spinone_np9 exact:9)
    add_hphi_mpi_test(mpi_nbodyg_spin_spinone exact:3)
    add_hphi_mpi_test(mpi_nbodyg_spin_spinone_np9 exact:9)

    # MPI consistency test labels
    set_tests_properties(
        mpi_nobatch_equivalence
        mpi_nobatch_equivalence_mpidouble
        mpi_nobatch_equivalence_interall
        mpi_nobatch_equivalence_interall_selfterm
        mpi_nobatch_equivalence_pairlift
        mpi_nobatch_equivalence_spinless
        PROPERTIES LABELS "mpi;nobatch")
    set_tests_properties(
        mpi_consistency_hubbard mpi_consistency_hubbardgc mpi_consistency_te_hubbard
        mpi_consistency_interall_selfterm
        mpi_consistency_te_hubbardgc_twobody mpi_consistency_te_hubbard_twobody
        mpi_nbody_interall_hubbardgc mpi_nbodyg_hubbardgc
        mpi_anomalous_hubbardgc
        mpi_nbody_interall_hubbard mpi_nbodyg_hubbard
        PROPERTIES LABELS "mpi;consistency;hubbard")
    set_tests_properties(
        mpi_consistency_spin mpi_consistency_spingc mpi_consistency_te_spin
        mpi_consistency_threebody_generalspin mpi_spin_partner_basis
        PROPERTIES LABELS "mpi;consistency;spin")
    set_tests_properties(
        mpi_nbody_interall_spingc mpi_nbodyg_spingc
        mpi_nbody_interall_spin mpi_nbodyg_spin
        PROPERTIES LABELS "mpi;consistency;spin;nbody")
    set_tests_properties(
        mpi_nbody_interall_spingc_spinone
        mpi_nbody_interall_spingc_spinone_np9
        mpi_nbodyg_spingc_spinone
        mpi_nbodyg_spingc_spinone_np9
        mpi_nbody_interall_spin_spinone
        mpi_nbody_interall_spin_spinone_np9
        mpi_nbodyg_spin_spinone
        mpi_nbodyg_spin_spinone_np9
        PROPERTIES LABELS "mpi;consistency;genspin;spinone;nbody")
    set_tests_properties(
        mpi_consistency_kondo mpi_consistency_kondo_nconserved_cg
        mpi_consistency_te_kondo
        PROPERTIES LABELS "mpi;consistency;kondo")
    set_tests_properties(
        mpi_nbody_interall_kondo_nconserved
        PROPERTIES LABELS "mpi;consistency;kondo;nbody")
    set_tests_properties(
        mpi_consistency_spinless mpi_consistency_spinless_GC
        PROPERTIES LABELS "mpi;consistency;spinless")
    set_tests_properties(
        mpi_nbody_interall_spinless mpi_nbodyg_spinless
        PROPERTIES LABELS "mpi;consistency;spinless;nbody")
    set_tests_properties(
        lanczos_hubbard_mpidouble lanczos_hubbardgc_mpidouble
        PROPERTIES LABELS "mpi;lanczos;hubbard;batching")

    # green_output partial-output/merge unit test (phase 3a Task 7). Unlike
    # elpa_eigen_check/elpa_redist_check/elpa_statepanel_check above, the
    # code this test exercises (GreenOutputMergePartials() and the partial
    # session API in src/green_output.c) is guarded only by "#ifdef MPI",
    # NOT by "_SCALAPACK"/"_ELPA" -- it has nothing to do with the
    # ScaLAPACK/ELPA eigensolver path, only with MPI-rank-local partial
    # Green-output files. So it is registered here, under plain
    # if(MPI_FOUND), and actually RUNS on any MPI build (ELPA/ScaLAPACK
    # present or not) rather than being gated behind if(USE_ELPA).
    # It links the real src/green_output.c + src/FileIO.c + src/wrapperMPI.c
    # + src/global.c + src/ErrorMessage.c (no HPhi-global stub objects
    # substituted) so the test exercises the actual merge/publish code
    # path, including the real childfopenMPI()/fopenMPI() ExpecLocal
    # per-rank file I/O the Mode 1 driver relies on.
    add_executable(green_partial_merge_check unit/green_partial_merge_check.c
        ${CMAKE_SOURCE_DIR}/src/green_output.c
        ${CMAKE_SOURCE_DIR}/src/FileIO.c
        ${CMAKE_SOURCE_DIR}/src/wrapperMPI.c
        ${CMAKE_SOURCE_DIR}/src/global.c
        ${CMAKE_SOURCE_DIR}/src/ErrorMessage.c)
    target_include_directories(green_partial_merge_check PRIVATE
        ${CMAKE_SOURCE_DIR}/src/include)
    target_compile_definitions(green_partial_merge_check PRIVATE -DMPI -DGREEN_OUTPUT_TESTING)
    target_link_libraries(green_partial_merge_check ${MPI_C_LIBRARIES} m ${HPHI_OPENMP_C_LIBRARIES})
    # Same run_with_mpi_precheck.sh + SKIP_RETURN_CODE 77 convention as the
    # other MPI unit tests. min:2 (not exact:2): every scenario in
    # unit/green_partial_merge_check.c is written to generalize to any
    # nprocs >= 2 (rank 0 / highest rank play fixed roles).
    add_test(
        NAME green_partial_merge_check
        COMMAND /bin/sh ${CMAKE_SOURCE_DIR}/test/run_with_mpi_precheck.sh
                min:2 ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:green_partial_merge_check>
                ${MPIEXEC_POSTFLAGS}
    )
    set_tests_properties(
        green_partial_merge_check
        PROPERTIES SKIP_RETURN_CODE 77 LABELS "fulldiag;green;unit;mpi"
    )
endif(MPI_FOUND)

if(USE_ELPA)
    configure_file(
        ${CMAKE_SOURCE_DIR}/test/cmake/elpa_configure_cache.cmake.in
        ${CMAKE_CURRENT_BINARY_DIR}/elpa_configure_cache.cmake
        @ONLY)
    add_test(
        NAME elpa_configure_check
        COMMAND ${CMAKE_COMMAND}
                -DHPHI_SOURCE_DIR=${CMAKE_SOURCE_DIR}
                -DHPHI_TEST_ROOT=${CMAKE_CURRENT_BINARY_DIR}/elpa_configure_check
                -DHPHI_PRELOAD_CACHE=${CMAKE_CURRENT_BINARY_DIR}/elpa_configure_cache.cmake
                -P ${CMAKE_SOURCE_DIR}/test/cmake/elpa_configure_check.cmake)
    set_tests_properties(
        elpa_configure_check
        PROPERTIES LABELS "elpa;cmake;validation")

    add_hphi_mpi_test(fulldiag_elpa_hubbard_chain min:2)
    add_hphi_mpi_test(fulldiag_output_open_failure exact:2)
    add_test(
        NAME fulldiag_eigenvector_output_elpa_np2
        COMMAND /bin/sh ${CMAKE_SOURCE_DIR}/test/run_with_mpi_precheck.sh
                exact:2 ${CMAKE_SOURCE_DIR}/test/fulldiag_eigenvector_output.sh
                ${CMAKE_SOURCE_DIR})
    set_tests_properties(
        fulldiag_eigenvector_output_elpa_np2
        PROPERTIES SKIP_RETURN_CODE 77 LABELS "fulldiag;elpa;eigenvector")
    set_property(
        TEST fulldiag_eigenvector_output_elpa_np2
        APPEND PROPERTY ENVIRONMENT "HPHI_FULLDIAG_SOLVER=3")
    set_tests_properties(
        fulldiag_output_open_failure
        PROPERTIES LABELS "fulldiag;elpa;validation" TIMEOUT 30)

    add_executable(elpa_eigen_check unit/elpa_eigen_check.c
        ${CMAKE_SOURCE_DIR}/src/matrixscalapack.c
        ${CMAKE_SOURCE_DIR}/src/matrixlapack_elpa.c)
    target_include_directories(elpa_eigen_check PRIVATE
        ${CMAKE_SOURCE_DIR}/src/include ${ELPA_INCLUDE_DIRS})
    target_compile_options(elpa_eigen_check PRIVATE ${ELPA_COMPILE_OPTIONS})
    target_compile_definitions(elpa_eigen_check PRIVATE -D_ELPA -D_SCALAPACK -DMPI)
    # SCALAPACK_LIBRARIES may be a single space-separated flag string from
    # config/*.cmake; normalize it into a list the same way src/CMakeLists.txt
    # does for the HPhi target, or the test target gets one malformed link arg.
    string(REGEX REPLACE "-L[ ]+" "-L" _ec_sc_libs "${SCALAPACK_LIBRARIES}")
    string(REGEX REPLACE "[ ]+" ";" _ec_sc_libs "${_ec_sc_libs}")
    target_link_libraries(elpa_eigen_check ${ELPA_LIBRARIES}
        ${_ec_sc_libs} ${LAPACK_LIBRARIES} ${MPI_C_LIBRARIES}
        ${MPI_Fortran_LIBRARIES} ${HPHI_FORTRAN_RUNTIME_LIBRARIES} m)
    # Wrapped with the same run_with_mpi_precheck.sh + SKIP_RETURN_CODE 77
    # convention as the other MPI tests in this file (see add_hphi_mpi_test),
    # rather than a bare add_test(mpiexec ...): on hosts without a usable
    # MPIRUN (or with too few ranks configured), this now skips cleanly
    # (exit 77) instead of failing/hanging trying to launch mpiexec directly.
    # Requires exactly 3 ranks (the grid assumed by unit/elpa_eigen_check.c),
    # hence mode "exact:3" like the other exact-rank-count MPI tests above.
    add_test(
        NAME elpa_eigen_check
        COMMAND /bin/sh ${CMAKE_SOURCE_DIR}/test/run_with_mpi_precheck.sh
                exact:3 ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 3
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:elpa_eigen_check>
                ${MPIEXEC_POSTFLAGS}
    )
    set_tests_properties(
        elpa_eigen_check
        PROPERTIES SKIP_RETURN_CODE 77 LABELS "fulldiag;elpa;unit"
    )

    add_executable(elpa_redist_check unit/elpa_redist_check.c
        ${CMAKE_SOURCE_DIR}/src/matrixscalapack.c
        ${CMAKE_SOURCE_DIR}/src/matrixlapack_elpa.c)
    target_include_directories(elpa_redist_check PRIVATE
        ${CMAKE_SOURCE_DIR}/src/include ${ELPA_INCLUDE_DIRS})
    target_compile_options(elpa_redist_check PRIVATE ${ELPA_COMPILE_OPTIONS})
    target_compile_definitions(elpa_redist_check PRIVATE -D_ELPA -D_SCALAPACK -DMPI)
    # _ec_sc_libs is the normalized SCALAPACK_LIBRARIES list computed above
    # for elpa_eigen_check; reuse it here for the same reason.
    target_link_libraries(elpa_redist_check ${ELPA_LIBRARIES}
        ${_ec_sc_libs} ${LAPACK_LIBRARIES} ${MPI_C_LIBRARIES}
        ${MPI_Fortran_LIBRARIES} ${HPHI_FORTRAN_RUNTIME_LIBRARIES} m)
    # Wrapped with the same run_with_mpi_precheck.sh + SKIP_RETURN_CODE 77
    # convention as elpa_eigen_check above. Unlike elpa_eigen_check,
    # unit/elpa_redist_check.c builds its BLACS grid from MPI_Dims_create
    # and works with any process count, so "min:2" (rather than
    # "exact:3") is enough; launch with 2 ranks to exercise the
    # non-divisible-N redistribution path with more than one owner.
    add_test(
        NAME elpa_redist_check
        COMMAND /bin/sh ${CMAKE_SOURCE_DIR}/test/run_with_mpi_precheck.sh
                min:2 ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:elpa_redist_check>
                ${MPIEXEC_POSTFLAGS}
    )
    set_tests_properties(
        elpa_redist_check
        PROPERTIES SKIP_RETURN_CODE 77 LABELS "fulldiag;elpa;unit"
    )

    add_executable(elpa_statepanel_check unit/elpa_statepanel_check.c
        ${CMAKE_SOURCE_DIR}/src/matrixscalapack.c
        ${CMAKE_SOURCE_DIR}/src/matrixlapack_elpa.c)
    target_include_directories(elpa_statepanel_check PRIVATE
        ${CMAKE_SOURCE_DIR}/src/include ${ELPA_INCLUDE_DIRS})
    target_compile_options(elpa_statepanel_check PRIVATE ${ELPA_COMPILE_OPTIONS})
    target_compile_definitions(elpa_statepanel_check PRIVATE -D_ELPA -D_SCALAPACK -DMPI)
    # _ec_sc_libs is the normalized SCALAPACK_LIBRARIES list computed above
    # for elpa_eigen_check; reuse it here for the same reason.
    target_link_libraries(elpa_statepanel_check ${ELPA_LIBRARIES}
        ${_ec_sc_libs} ${LAPACK_LIBRARIES} ${MPI_C_LIBRARIES}
        ${MPI_Fortran_LIBRARIES} ${HPHI_FORTRAN_RUNTIME_LIBRARIES} m)
    # Same run_with_mpi_precheck.sh + SKIP_RETURN_CODE 77 convention as
    # elpa_redist_check; RedistBlockCyclicToStatePanel's default check
    # (N=97) also builds its BLACS grid from MPI_Dims_create and works
    # with any process count, so "min:2" is enough.
    add_test(
        NAME elpa_statepanel_check
        COMMAND /bin/sh ${CMAKE_SOURCE_DIR}/test/run_with_mpi_precheck.sh
                min:2 ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:elpa_statepanel_check>
                ${MPIEXEC_POSTFLAGS}
    )
    set_tests_properties(
        elpa_statepanel_check
        PROPERTIES SKIP_RETURN_CODE 77 LABELS "fulldiag;elpa;unit"
    )

    # Dedicated small-N edge case: reuse the same source (NDIM
    # overridable at compile time) with N=2 and exactly 3 ranks, so the
    # frozen ownership formula (NC=ceil(2/3)=1) guarantees rank 2 owns
    # zero states -- exercising the "zero-owner ranks participate with a
    # 1-element dummy buffer + valid descriptor" path that is easy to
    # miss with only the np-vs-N=97 combinations exercised above.
    add_executable(elpa_statepanel_zero_owner unit/elpa_statepanel_check.c
        ${CMAKE_SOURCE_DIR}/src/matrixscalapack.c
        ${CMAKE_SOURCE_DIR}/src/matrixlapack_elpa.c)
    target_include_directories(elpa_statepanel_zero_owner PRIVATE
        ${CMAKE_SOURCE_DIR}/src/include ${ELPA_INCLUDE_DIRS})
    target_compile_options(elpa_statepanel_zero_owner PRIVATE ${ELPA_COMPILE_OPTIONS})
    target_compile_definitions(elpa_statepanel_zero_owner PRIVATE -D_ELPA -D_SCALAPACK -DMPI -DNDIM=2)
    target_link_libraries(elpa_statepanel_zero_owner ${ELPA_LIBRARIES}
        ${_ec_sc_libs} ${LAPACK_LIBRARIES} ${MPI_C_LIBRARIES}
        ${MPI_Fortran_LIBRARIES} ${HPHI_FORTRAN_RUNTIME_LIBRARIES} m)
    add_test(
        NAME elpa_statepanel_zero_owner
        COMMAND /bin/sh ${CMAKE_SOURCE_DIR}/test/run_with_mpi_precheck.sh
                exact:3 ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 3
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:elpa_statepanel_zero_owner>
                ${MPIEXEC_POSTFLAGS}
    )
    set_tests_properties(
        elpa_statepanel_zero_owner
        PROPERTIES SKIP_RETURN_CODE 77 LABELS "fulldiag;elpa;unit"
    )

    # The two redistribution checks above, run through several pzgemr2d_
    # calls. Production moves at most 2^26 elements per call, so it splits
    # the matrix only for N > 8192: one call for N=48620 (N*N > 2^31 - 1)
    # returned a wrong matrix with exit code 0. Here matrixscalapack.c is
    # compiled with a small limit. 1000 elements gives 10-column calls at
    # N=97; calls then straddle the boundary between panel owners (column
    # 49/50 with 2 ranks, 33/34 and 66/67 with 3) and the last call has 7
    # columns. A limit of 2 at N=2 with 3 ranks gives one column per call
    # while rank 2 owns no state. REDIST_EXPECT_TILED makes each check fail
    # if its limit does not split the matrix.
    function(add_elpa_redist_tile_check exe source max_elements)
        add_executable(${exe} unit/${source}.c
            ${CMAKE_SOURCE_DIR}/src/matrixscalapack.c
            ${CMAKE_SOURCE_DIR}/src/matrixlapack_elpa.c)
        target_include_directories(${exe} PRIVATE
            ${CMAKE_SOURCE_DIR}/src/include ${ELPA_INCLUDE_DIRS})
        target_compile_options(${exe} PRIVATE ${ELPA_COMPILE_OPTIONS})
        target_compile_definitions(${exe} PRIVATE -D_ELPA -D_SCALAPACK -DMPI
            -DHPHI_REDIST_MAX_ELEMENTS_PER_CALL=${max_elements}
            -DREDIST_EXPECT_TILED ${ARGN})
        target_link_libraries(${exe} ${ELPA_LIBRARIES}
            ${_ec_sc_libs} ${LAPACK_LIBRARIES} ${MPI_C_LIBRARIES}
            ${MPI_Fortran_LIBRARIES} ${HPHI_FORTRAN_RUNTIME_LIBRARIES} m)
    endfunction()
    function(add_elpa_redist_tile_test name exe mode nranks)
        add_test(
            NAME ${name}
            COMMAND /bin/sh ${CMAKE_SOURCE_DIR}/test/run_with_mpi_precheck.sh
                    ${mode} ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${nranks}
                    ${MPIEXEC_PREFLAGS} $<TARGET_FILE:${exe}>
                    ${MPIEXEC_POSTFLAGS}
        )
        set_tests_properties(${name}
            PROPERTIES SKIP_RETURN_CODE 77 LABELS "fulldiag;elpa;unit")
    endfunction()
    add_elpa_redist_tile_check(elpa_redist_check_tiles elpa_redist_check 1000)
    add_elpa_redist_tile_check(elpa_statepanel_check_tiles elpa_statepanel_check 1000)
    add_elpa_redist_tile_check(elpa_statepanel_zero_owner_tiles elpa_statepanel_check 2 -DNDIM=2)
    add_elpa_redist_tile_test(elpa_redist_check_tiles elpa_redist_check_tiles min:2 2)
    add_elpa_redist_tile_test(elpa_redist_check_tiles_np3 elpa_redist_check_tiles exact:3 3)
    add_elpa_redist_tile_test(elpa_statepanel_check_tiles elpa_statepanel_check_tiles min:2 2)
    add_elpa_redist_tile_test(elpa_statepanel_check_tiles_np3 elpa_statepanel_check_tiles exact:3 3)
    add_elpa_redist_tile_test(elpa_statepanel_zero_owner_tiles elpa_statepanel_zero_owner_tiles exact:3 3)

    # ExpecMode 0/1/(2) equivalence (phase 3a Task 7): same FullDiag problem,
    # ExpecMode 0 (serial) vs ExpecMode 1 (state-task-parallel) vs a single
    # ExpecMode 2 sanity case (3a: 2 downgrades to 1, so it must reproduce
    # ExpecMode 1's own result and print the downgrade INFO), compared on
    # both zvo_phys_* (S^2/Sz included) and every Green aggregate file
    # (per-state and aggregated kinds). Requires Solver 1 (ScaLAPACK) or 3
    # (ELPA) for ExpecMode to be accepted at all (see readdef.c's
    # cErrExpecMode gate), so -- like fulldiag_elpa_hubbard_chain above --
    # this is genuinely registration-only on a non-ELPA/non-ScaLAPACK build:
    # there is no way to exercise it without one of those solvers compiled
    # in, regardless of MPI availability.
    # Registered as two SEPARATE named ctest cases (not one min:2 case)
    # because np=3 specifically exercises non-divisible state-panel
    # ownership (script takes its process count from ${MPIRUN} via the
    # precheck wrapper; it does not launch a second np internally). Both
    # names point at the SAME script (test/fulldiag_expecmode_equiv.sh),
    # so add_test() is used directly here rather than the
    # add_hphi_mpi_test() macro (which assumes the ctest NAME and the
    # script's base filename match).
    add_test(
        NAME fulldiag_expecmode_equiv_np2
        COMMAND /bin/sh ${CMAKE_SOURCE_DIR}/test/run_with_mpi_precheck.sh
                exact:2 ${CMAKE_SOURCE_DIR}/test/fulldiag_expecmode_equiv.sh
    )
    add_test(
        NAME fulldiag_expecmode_equiv_np3
        COMMAND /bin/sh ${CMAKE_SOURCE_DIR}/test/run_with_mpi_precheck.sh
                exact:3 ${CMAKE_SOURCE_DIR}/test/fulldiag_expecmode_equiv.sh
    )
    set_tests_properties(
        fulldiag_expecmode_equiv_np2 fulldiag_expecmode_equiv_np3
        PROPERTIES SKIP_RETURN_CODE 77 LABELS "fulldiag;elpa;expecmode"
    )
endif(USE_ELPA)

# This case exercises the ScaLAPACK solver and must remain available in a
# USE_SCALAPACK=ON, USE_ELPA=OFF build as well as in an ELPA build.
if(USE_SCALAPACK)
    add_hphi_mpi_test(fulldiag_scalapack_dim1 min:2)
    set_tests_properties(fulldiag_scalapack_dim1
        PROPERTIES LABELS "fulldiag;scalapack;mpi" TIMEOUT 60)
    add_hphi_mpi_test(fulldiag_output_open_failure_scalapack exact:2)
    set_tests_properties(
        fulldiag_output_open_failure_scalapack
        PROPERTIES LABELS "fulldiag;scalapack;validation" TIMEOUT 30)
    set_property(
        TEST fulldiag_output_open_failure_scalapack
        APPEND PROPERTY ENVIRONMENT "HPHI_FULLDIAG_SOLVER=1")

    add_test(
        NAME fulldiag_eigenvector_output_scalapack_np2
        COMMAND /bin/sh ${CMAKE_SOURCE_DIR}/test/run_with_mpi_precheck.sh
                exact:2 ${CMAKE_SOURCE_DIR}/test/fulldiag_eigenvector_output.sh
                ${CMAKE_SOURCE_DIR})
    set_tests_properties(
        fulldiag_eigenvector_output_scalapack_np2
        PROPERTIES SKIP_RETURN_CODE 77 LABELS "fulldiag;scalapack;eigenvector")
    set_property(
        TEST fulldiag_eigenvector_output_scalapack_np2
        APPEND PROPERTY ENVIRONMENT "HPHI_FULLDIAG_SOLVER=1")

    add_test(
        NAME fulldiag_expecmode_scalapack_np2
        COMMAND /bin/sh ${CMAKE_SOURCE_DIR}/test/run_with_mpi_precheck.sh
                exact:2 ${CMAKE_SOURCE_DIR}/test/fulldiag_expecmode_equiv.sh
    )
    # np=3 specifically exercises non-divisible state-panel ownership AND the
    # ScaLAPACK degenerate-subspace basis non-reproducibility across separate
    # launches (blocker-2): the maintainer's flake reproduced only at
    # ScaLAPACK np=3, which CI previously did not register. The *_eigen.dat
    # comparison is now degeneracy-safe (per-(operator,level) sums), so this
    # variant must run repeatedly clean.
    add_test(
        NAME fulldiag_expecmode_scalapack_np3
        COMMAND /bin/sh ${CMAKE_SOURCE_DIR}/test/run_with_mpi_precheck.sh
                exact:3 ${CMAKE_SOURCE_DIR}/test/fulldiag_expecmode_equiv.sh
    )
    set_tests_properties(
        fulldiag_expecmode_scalapack_np2 fulldiag_expecmode_scalapack_np3
        PROPERTIES SKIP_RETURN_CODE 77 LABELS "fulldiag;scalapack;expecmode"
    )
    set_property(
        TEST fulldiag_expecmode_scalapack_np2
        APPEND PROPERTY ENVIRONMENT "HPHI_FULLDIAG_SOLVER=1")
    set_property(
        TEST fulldiag_expecmode_scalapack_np3
        APPEND PROPERTY ENVIRONMENT "HPHI_FULLDIAG_SOLVER=1")
endif(USE_SCALAPACK)

add_hphi_test(symmetry_te)
set_tests_properties(symmetry_te PROPERTIES LABELS "symmetry;te")

add_hphi_test(symmetry_te_dynamic)
set_tests_properties(symmetry_te_dynamic PROPERTIES LABELS "symmetry;te")

foreach(_spingc_suite basis validation fulldiag observables checkpoint thermal te)
    add_hphi_test(symmetry_spingc_${_spingc_suite})
    set_tests_properties(symmetry_spingc_${_spingc_suite}
        PROPERTIES LABELS "symmetry;spingc")
endforeach()
set_property(TEST symmetry_spingc_thermal APPEND PROPERTY LABELS "tpq;ctpq")

set_property(TEST symmetry_spingc_te APPEND PROPERTY LABELS "te")

set_property(TEST symmetry_spingc_validation APPEND PROPERTY LABELS "validation")
set_property(TEST symmetry_spingc_basis APPEND PROPERTY LABELS "basis")
set_property(TEST symmetry_spingc_fulldiag APPEND PROPERTY LABELS "fulldiag")
set_property(TEST symmetry_spingc_observables APPEND PROPERTY LABELS "lobcg;lanczos;correlation")
set_property(TEST symmetry_spingc_checkpoint APPEND PROPERTY LABELS "checkpoint;lobcg")
if(USE_SCALAPACK)
    set_property(TEST symmetry_spingc_fulldiag APPEND PROPERTY
        ENVIRONMENT "HPHI_HAS_SCALAPACK=1")
endif()
if(ELPA_FOUND)
    set_property(TEST symmetry_spingc_fulldiag APPEND PROPERTY
        ENVIRONMENT "HPHI_HAS_ELPA=1")
endif()

add_hphi_test(symmetry_kondo_basis)
set_tests_properties(symmetry_kondo_basis PROPERTIES LABELS "symmetry;kondo;basis")
add_hphi_test(symmetry_kondo_validation)
set_tests_properties(symmetry_kondo_validation PROPERTIES LABELS "symmetry;kondo;validation")
add_hphi_test(symmetry_kondo_fulldiag)
set_tests_properties(symmetry_kondo_fulldiag PROPERTIES LABELS "symmetry;kondo;fulldiag")
add_hphi_test(symmetry_kondo_observables)
set_tests_properties(symmetry_kondo_observables PROPERTIES LABELS "symmetry;kondo;lobcg;lanczos;correlation")

add_hphi_test(symmetry_kondo_thermal)
set_tests_properties(symmetry_kondo_thermal PROPERTIES LABELS "symmetry;kondo;tpq;ctpq;correlation")

add_hphi_test(symmetry_kondo_checkpoint)
set_tests_properties(symmetry_kondo_checkpoint PROPERTIES LABELS "symmetry;kondo;checkpoint;lobcg")

add_hphi_test(symmetry_kondo_te)
set_tests_properties(symmetry_kondo_te PROPERTIES LABELS "symmetry;kondo;te;checkpoint;correlation")
set_tests_properties(symmetry_spingc_te symmetry_kondo_te PROPERTIES SKIP_RETURN_CODE 77)

if(USE_SCALAPACK)
    set_property(TEST symmetry_kondo_fulldiag APPEND PROPERTY
        ENVIRONMENT "HPHI_HAS_SCALAPACK=1")
endif()
if(ELPA_FOUND)
    set_property(TEST symmetry_kondo_fulldiag APPEND PROPERTY
        ENVIRONMENT "HPHI_HAS_ELPA=1")
endif()
set_tests_properties(symmetry_kondo_basis symmetry_kondo_observables
    symmetry_kondo_checkpoint symmetry_kondo_thermal symmetry_kondo_te
    symmetry_kondo_fulldiag PROPERTIES TIMEOUT 1800)

# Hubbard/tJ with Ncond only (HubbardNConserved/tJNConserved) in a TransSym sector.
add_hphi_test(symmetry_nconserved_basis)
set_tests_properties(symmetry_nconserved_basis PROPERTIES LABELS "symmetry;nconserved;basis")
add_hphi_test(symmetry_nconserved_core)
set_tests_properties(symmetry_nconserved_core PROPERTIES
    LABELS "symmetry;nconserved;lobcg;lanczos;correlation;fulldiag")
add_hphi_test(symmetry_nconserved_io_restart)
set_tests_properties(symmetry_nconserved_io_restart PROPERTIES
    LABELS "symmetry;nconserved;checkpoint;fulldiag;restart")
# The np16 CI baseline excludes this suite by name; it runs at np16 before release.
add_hphi_test(symmetry_nconserved_evolution)
set_tests_properties(symmetry_nconserved_evolution PROPERTIES
    LABELS "symmetry;nconserved;tpq;ctpq;te;correlation")
if(USE_SCALAPACK)
    set_property(TEST symmetry_nconserved_core APPEND PROPERTY
        ENVIRONMENT "HPHI_HAS_SCALAPACK=1")
endif()
if(ELPA_FOUND)
    set_property(TEST symmetry_nconserved_core APPEND PROPERTY
        ENVIRONMENT "HPHI_HAS_ELPA=1")
endif()
set_tests_properties(symmetry_nconserved_basis symmetry_nconserved_core
    symmetry_nconserved_io_restart symmetry_nconserved_evolution PROPERTIES TIMEOUT 1800)

# HubbardGC/SpinlessFermionGC sectors, ParticleParity, AnomalousTerm and AnomalousG.
add_hphi_test(symmetry_fermion_gc_basis)
set_tests_properties(symmetry_fermion_gc_basis PROPERTIES
    LABELS "symmetry;fermion_gc;anomalous;basis")
add_hphi_test(symmetry_fermion_gc_core)
set_tests_properties(symmetry_fermion_gc_core PROPERTIES
    LABELS "symmetry;fermion_gc;anomalous;lobcg;lanczos;correlation;fulldiag")
add_hphi_test(symmetry_fermion_gc_io_restart)
set_tests_properties(symmetry_fermion_gc_io_restart PROPERTIES
    LABELS "symmetry;fermion_gc;anomalous;checkpoint;fulldiag;restart")
# The np16 CI baseline excludes this suite by name; it runs at np16 before release.
add_hphi_test(symmetry_fermion_gc_evolution)
set_tests_properties(symmetry_fermion_gc_evolution PROPERTIES
    LABELS "symmetry;fermion_gc;anomalous;tpq;ctpq;te;correlation")
if(USE_SCALAPACK)
    set_property(TEST symmetry_fermion_gc_core APPEND PROPERTY
        ENVIRONMENT "HPHI_HAS_SCALAPACK=1")
endif()
if(ELPA_FOUND)
    set_property(TEST symmetry_fermion_gc_core APPEND PROPERTY
        ENVIRONMENT "HPHI_HAS_ELPA=1")
endif()
set_tests_properties(symmetry_fermion_gc_basis symmetry_fermion_gc_core
    symmetry_fermion_gc_io_restart symmetry_fermion_gc_evolution PROPERTIES TIMEOUT 1800)

# Spin(2Sz=0)/SpinGC sectors of the spin flip Px = prod_i sigma^x_i (SpinFlipParity).
add_hphi_test(symmetry_spinflip_basis)
set_tests_properties(symmetry_spinflip_basis PROPERTIES
    LABELS "symmetry;spinflip;basis")
add_hphi_test(symmetry_spinflip_core)
set_tests_properties(symmetry_spinflip_core PROPERTIES
    LABELS "symmetry;spinflip;lobcg;lanczos;correlation;fulldiag")
if(USE_SCALAPACK)
    set_property(TEST symmetry_spinflip_core APPEND PROPERTY
        ENVIRONMENT "HPHI_HAS_SCALAPACK=1")
endif()
if(ELPA_FOUND)
    set_property(TEST symmetry_spinflip_core APPEND PROPERTY
        ENVIRONMENT "HPHI_HAS_ELPA=1")
endif()
add_hphi_test(symmetry_spinflip_io_restart)
set_tests_properties(symmetry_spinflip_io_restart PROPERTIES
    LABELS "symmetry;spinflip;checkpoint;fulldiag;restart")
# The np16 CI baseline excludes this suite by name; it runs at np16 before release.
add_hphi_test(symmetry_spinflip_evolution)
set_tests_properties(symmetry_spinflip_evolution PROPERTIES
    LABELS "symmetry;spinflip;tpq;ctpq;te;correlation")
set_tests_properties(symmetry_spinflip_basis symmetry_spinflip_core
    symmetry_spinflip_io_restart symmetry_spinflip_evolution PROPERTIES TIMEOUT 1800)

add_executable(unittest_restart_digest ${CMAKE_SOURCE_DIR}/test/unit/restart_digest_check.c ${CMAKE_SOURCE_DIR}/src/restart_digest.c)
target_include_directories(unittest_restart_digest PRIVATE ${CMAKE_SOURCE_DIR}/src/include ${CMAKE_SOURCE_DIR}/test/unit)
add_test(NAME unittest_restart_digest COMMAND unittest_restart_digest)
set_tests_properties(unittest_restart_digest PROPERTIES LABELS "unit;restart")

add_executable(unittest_restart_checkpoint
    ${CMAKE_SOURCE_DIR}/test/unit/restart_checkpoint_check.c
    ${CMAKE_SOURCE_DIR}/src/restart_checkpoint.c
    ${CMAKE_SOURCE_DIR}/src/restart_digest.c
    ${CMAKE_SOURCE_DIR}/src/restart_manifest.c
    ${CMAKE_SOURCE_DIR}/src/restart_manifest_io.c
    ${CMAKE_SOURCE_DIR}/src/wrapperMPI.c
    ${CMAKE_SOURCE_DIR}/src/global.c
    ${CMAKE_SOURCE_DIR}/src/splash.c)
target_include_directories(unittest_restart_checkpoint PRIVATE
    ${CMAKE_SOURCE_DIR}/src/include ${CMAKE_SOURCE_DIR}/test/unit)
target_compile_definitions(unittest_restart_checkpoint PRIVATE DSFMT_MEXP=19937)
target_link_libraries(unittest_restart_checkpoint m ${HPHI_OPENMP_C_LIBRARIES})
if(MPI_FOUND)
    target_link_libraries(unittest_restart_checkpoint ${MPI_C_LIBRARIES})
endif()
add_test(NAME unittest_restart_checkpoint COMMAND unittest_restart_checkpoint)
set_tests_properties(unittest_restart_checkpoint PROPERTIES LABELS "unit;restart" TIMEOUT 60)
if(MPI_FOUND)
    add_test(NAME unittest_restart_checkpoint_mpi
        COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 4
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:unittest_restart_checkpoint>
                ${MPIEXEC_POSTFLAGS})
    set_tests_properties(unittest_restart_checkpoint_mpi PROPERTIES
        LABELS "unit;restart;mpi" PROCESSORS 4 TIMEOUT 60)
endif()

add_hphi_test(restart_cg_contract)
set_tests_properties(restart_cg_contract PROPERTIES LABELS "restart;cg;validation" TIMEOUT 900)
if(NOT ENABLE_MPI OR NOT MPI_FOUND)
    set_property(TEST restart_cg_contract APPEND PROPERTY ENVIRONMENT "HPHI_TEST_MPI_TIMERS=0")
endif()

add_hphi_test(restart_cg_noop)
set_tests_properties(restart_cg_noop PROPERTIES LABELS "restart;cg;validation" TIMEOUT 900)

add_hphi_test(restart_publish_failures)
set_tests_properties(restart_publish_failures PROPERTIES
    LABELS "restart;validation" TIMEOUT 1200)

add_hphi_test(restart_legacy_compat)
set_tests_properties(restart_legacy_compat PROPERTIES
    LABELS "restart;validation" TIMEOUT 1200)

add_hphi_test(restart_te_contract)
set_tests_properties(restart_te_contract PROPERTIES LABELS "restart;te;validation" TIMEOUT 900)

add_test(NAME restart_contract_diagnostics
    COMMAND /bin/sh ${CMAKE_SOURCE_DIR}/test/restart_contract_diagnostics.sh)
set_tests_properties(restart_contract_diagnostics PROPERTIES
    LABELS "restart;te;validation" TIMEOUT 300)

add_hphi_test(restart_import)
set_tests_properties(restart_import PROPERTIES LABELS "restart;te;validation" TIMEOUT 900)

add_hphi_test(interall_contraction)
set_tests_properties(interall_contraction PROPERTIES
    LABELS "interall;fulldiag;lobcg;te" TIMEOUT 900)

add_test(NAME fixed_sz_term_validation
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/fixed_sz_term_validation.py $<TARGET_FILE:HPhi>)
set_tests_properties(fixed_sz_term_validation PROPERTIES
    LABELS "spin;hubbard;kondo;tj;validation" ENVIRONMENT "OMP_NUM_THREADS=1" TIMEOUT 120)

add_hphi_test(interall_diagonal_hermite)
set_tests_properties(interall_diagonal_hermite PROPERTIES
    LABELS "interall;validation" TIMEOUT 120 ENVIRONMENT "OMP_NUM_THREADS=1")

add_test(NAME interall_manual_example
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/interall_manual_example.py
        $<TARGET_FILE:HPhi> ${CMAKE_SOURCE_DIR}/doc)
set_tests_properties(interall_manual_example PROPERTIES
    LABELS "interall;fulldiag" ENVIRONMENT "OMP_NUM_THREADS=1" TIMEOUT 120)

add_hphi_mpi_test(restart_redistribute min:4)
set_tests_properties(restart_redistribute PROPERTIES
    LABELS "restart;mpi;validation" TIMEOUT 1800)

add_hphi_mpi_test(restart_legacy_sources min:4)
set_tests_properties(restart_legacy_sources PROPERTIES
    LABELS "restart;mpi;validation" TIMEOUT 1800)
