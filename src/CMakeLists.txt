# include guard
if(${CMAKE_PROJECT_NAME} STREQUAL "Project")
  message(FATAL_ERROR "cmake should not be executed directly in subdirectory.")
endif(${CMAKE_PROJECT_NAME} STREQUAL "Project")

add_subdirectory(komega)

include_directories(include)
include_directories(${STDFACE_DIR})
add_definitions(-D_HPhi)
add_definitions(-DDSFMT_MEXP=19937)

# Create executable
add_executable(HPhi)

# Core sources
target_sources(HPhi PRIVATE
  FileIO.c HPhiMain.c HPhiTrans.c bitcalc.c check.c CheckMPI.c
  dSFMT.c diagonalcalc.c global.c log.c input.c output.c output_list.c
  restart_manifest.c restart_manifest_io.c restart_digest.c restart_checkpoint.c
  restart_output.c restart_output_core.c tpq_restart.c
  readdef.c sz.c vec12.c xsetmem.c ErrorMessage.c LogMessage.c
  ProgressMessage.c wrapperMPI.c splash.c time.c eigenIO.c struct.c
  version.c
  nbody_interall.c anomalous_pair.c green_output.c symmetry_basis.c symmetry_basis_io.c
  symmetry_diagonal.c symmetry_terms.c symmetry_correlation.c symmetry_directory.c symmetry_distribution.c symmetry_matvec_plan.c
  symmetry_memory_policy.c symmetry_mpi_exchange.c
  symmetry_state_enumerator.c symmetry_sector.c symmetry_checkpoint.c symmetry_te.c
  symmetry_hamiltonian_io.c symmetry_fulldiag.c
  symmetry_observables.c symmetry_kondo.c symmetry_kondo_terms.c
  symmetry_vector_halo.c
)

# Multiply operations
target_sources(HPhi PRIVATE
  Multiply.c mltply.c mltply_csr.c mltply_csr_mpi.c mltplySpin.c mltplyHubbard.c
  mltplyMPIHubbard.c mltplyMPISpin.c mltplyMPIBoost.c
  mltplyHubbardCore.c mltplySpinCore.c
  mltplyMPIHubbardCore.c mltplyMPISpinCore.c
  mltplySpinless.c mltplyMPISpinlessFermion.c mltplyMPIBatched.c mpi_partner_basis.c
  mltplySpinSym.c
)

# Lanczos solver
target_sources(HPhi PRIVATE
  CalcByLanczos.c CG_EigenVector.c
  Lanczos_EigenValue.c Lanczos_EigenVector.c
)

# LOBCG solver
target_sources(HPhi PRIVATE
  CalcByLOBPCG.c
)

# TPQ calculations
target_sources(HPhi PRIVATE
  CalcByTPQ.c FirstMultiply.c CalcByCanonicalTPQ.c MakeIniVec.c
)

# Full diagonalization
target_sources(HPhi PRIVATE
  CalcByFullDiag.c lapack_diag.c makeHam.c makeHamSym.c expec_trace_ham.c
  blas_check.c matrixlapack.c matrixlapack_magma.c matrixlapack_elpa.c matrixscalapack.c
)

# Spectrum calculations
target_sources(HPhi PRIVATE
  CalcSpectrum.c CalcSpectrumByBiCG.c CalcSpectrumByLanczos.c
  CalcSpectrumByTPQ.c CalcSpectrumByFullDiag.c CalcSpectrumByKPM.c CalcSpectrumByBlockBiCG.c
  SingleEx.c SingleExHubbard.c
  PairEx.c PairExHubbard.c PairExSpin.c PairExSpinless.c
  ExcitationSectorShift.c
)

# Time evolution
target_sources(HPhi PRIVATE
  CalcByTEM.c TEKrylov.c
)

# Physical quantities
target_sources(HPhi PRIVATE
  expec_cisajs.c expec_cisajscktaltdc.c expec_totalspin.c
  nbody_correlation.c phys.c expec_energy_flct.c
  phys_distributed.c phys_distributed_local.c expec_trace.c
  expec_trace_finalize.c
  rearray_interactions.c
)

# Common utilities
target_sources(HPhi PRIVATE
  common/setmemory.c
)

# StdFace library
target_sources(HPhi PRIVATE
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
  ${STDFACE_DIR}/src/Wannier90.c
)

# Hash of the commit, shown by "HPhi -v". version_git.h is written when cmake
# is run and is checked again at every build.
set(HPHI_VERSION_GIT_H ${CMAKE_CURRENT_BINARY_DIR}/version_git.h)
set(HPHI_GIT_HASH_COMMAND
  ${CMAKE_COMMAND} -DSOURCE_DIR=${CMAKE_SOURCE_DIR} -DOUTPUT=${HPHI_VERSION_GIT_H}
  -P ${CMAKE_SOURCE_DIR}/cmake/git_hash.cmake)
execute_process(COMMAND ${HPHI_GIT_HASH_COMMAND})
add_custom_target(hphi_git_hash
  COMMAND ${HPHI_GIT_HASH_COMMAND}
  BYPRODUCTS ${HPHI_VERSION_GIT_H}
  COMMENT "Checking the hash of the commit"
  VERBATIM)
add_dependencies(HPhi hphi_git_hash)
target_include_directories(HPhi PRIVATE ${CMAKE_CURRENT_BINARY_DIR})
set_source_files_properties(version.c PROPERTIES
  COMPILE_DEFINITIONS HPHI_HAVE_VERSION_GIT_H)

target_link_libraries(HPhi komega ${LAPACK_LIBRARIES} m ${HPHI_OPENMP_C_LIBRARIES})
# expec_trace.c uses clock_gettime(CLOCK_MONOTONIC); on older glibc (< 2.17)
# that symbol lives in librt. Link it when such a librt exists (harmless
# no-op on modern glibc; absent and skipped on macOS).
include(CheckLibraryExists)
check_library_exists(rt clock_gettime "" HPHI_CLOCK_GETTIME_IN_RT)
if(HPHI_CLOCK_GETTIME_IN_RT)
  target_link_libraries(HPhi rt)
endif()
if(MPI_FOUND)
  target_link_libraries(HPhi ${MPI_C_LIBRARIES})
endif(MPI_FOUND)

if(MAGMA_FOUND)
  target_link_libraries(HPhi ${MAGMA_C_LIBRARIES})
  add_definitions(-D_MAGMA)
endif(MAGMA_FOUND)
if(ELPA_FOUND)
  include_directories(${ELPA_INCLUDE_DIRS})
  target_compile_options(HPhi PRIVATE ${ELPA_COMPILE_OPTIONS})
  target_link_libraries(HPhi ${ELPA_LIBRARIES})
  add_definitions(-D_ELPA)
  if(ELPA_HAVE_SETUP_GPU)
    add_definitions(-D_ELPA_GPU)
  endif(ELPA_HAVE_SETUP_GPU)
endif(ELPA_FOUND)
if(CUDA_FOUND)
  target_link_libraries(HPhi ${CUDA_LIBRARIES})
endif(CUDA_FOUND)

if(USE_SCALAPACK)
  target_link_libraries(HPhi ${SCALAPACK_LIBRARIES}
    ${MPI_Fortran_LIBRARIES} ${HPHI_FORTRAN_RUNTIME_LIBRARIES})
  message(STATUS "SCALAPACK_LIBRARIES: ${SCALAPACK_LIBRARIES}")
endif(USE_SCALAPACK)


install(TARGETS HPhi RUNTIME DESTINATION bin)

# Test-only entry point sharing the configured production source/flags.
get_target_property(_sector_sources HPhi SOURCES)
add_executable(unittest_symmetry_sector_probe ${_sector_sources}
  ${CMAKE_SOURCE_DIR}/test/symmetry_sector_probe.c
  ${CMAKE_SOURCE_DIR}/test/symmetry_fulldiag_probe.c
  ${CMAKE_SOURCE_DIR}/test/restart_probe.c)
foreach(_sector_property INCLUDE_DIRECTORIES COMPILE_DEFINITIONS
    COMPILE_OPTIONS LINK_LIBRARIES LINK_FLAGS)
  get_target_property(_sector_value HPhi ${_sector_property})
  if(NOT "${_sector_value}" MATCHES "-NOTFOUND$")
    set_property(TARGET unittest_symmetry_sector_probe
      PROPERTY ${_sector_property} "${_sector_value}")
  endif()
endforeach()
target_compile_definitions(unittest_symmetry_sector_probe PRIVATE HPHI_TEST_SYMMETRY_PROBE)
target_include_directories(unittest_symmetry_sector_probe PRIVATE ${CMAKE_SOURCE_DIR}/test)

add_custom_command(TARGET unittest_symmetry_sector_probe POST_BUILD
  COMMAND ${CMAKE_COMMAND} -E copy_if_different
    $<TARGET_FILE:unittest_symmetry_sector_probe>
    $<TARGET_FILE_DIR:unittest_symmetry_sector_probe>/unittest_symmetry_spingc_probe${CMAKE_EXECUTABLE_SUFFIX})
add_custom_target(unittest_symmetry_spingc_probe DEPENDS unittest_symmetry_sector_probe)
