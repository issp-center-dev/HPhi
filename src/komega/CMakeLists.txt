# include guard
if(${CMAKE_PROJECT_NAME} STREQUAL "Project")
  message(FATAL_ERROR "cmake should not be executed directly in subdirectory.")
endif(${CMAKE_PROJECT_NAME} STREQUAL "Project")

add_definitions(-D__NO_ZDOT)
# The sources in this directory are verbatim copies of Komega
# (https://github.com/issp-center-dev/Komega, src/); do not edit them here.
# The upstream revision and the list of the files are in README.md.
# Komega selects its MPI reductions with __MPI (HPhi uses MPI).
if(MPI_FOUND)
  add_definitions(-D__MPI)
endif(MPI_FOUND)
# komega_ss.F90 (Sakurai-Sugiura method), komega_expm.F90 (Krylov time evolution)
# and komega_bbicg.F90 (shifted block BiCG) are separate libraries in Komega
# because they need LAPACK; HPhi links LAPACK anyway, so that they are built
# into this one. komega_kpm.F90 (kernel polynomial method) needs BLAS only.
set(SOURCES_KOMEGA komega_bicg.F90 komega_math.F90 komega_vals.F90 komega_ss.F90
    komega_kpm.F90 komega_expm.F90 komega_bbicg.F90)
if(MPI_Fortran_FOUND)
  add_definitions(${MPI_Fortran_COMPILE_FLAGS})
  link_directories(${MPI_Fortran_LIBRARY_DIRS})
  include_directories(${MPI_Fortran_INCLUDE_PATH})
endif(MPI_Fortran_FOUND)

add_library(komega ${SOURCES_KOMEGA})
target_link_libraries(komega ${LAPACK_LIBRARIES} m)
if(MPI_Fortran_FOUND)
  target_link_libraries(komega ${MPI_Fortran_LIBRARIES})
endif(MPI_Fortran_FOUND)
install(TARGETS komega ARCHIVE DESTINATION lib LIBRARY DESTINATION lib RUNTIME DESTINATION bin)
