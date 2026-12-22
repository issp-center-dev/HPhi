# include guard
if(${CMAKE_PROJECT_NAME} STREQUAL "Project")
  message(FATAL_ERROR "cmake should not be executed directly in subdirectory.")
endif(${CMAKE_PROJECT_NAME} STREQUAL "Project")

add_definitions(-D__NO_ZDOT)
# The sources in this directory are verbatim copies of Komega
# (https://github.com/issp-center-dev/Komega, src/); do not edit them here.
# Komega selects its MPI reductions with __MPI (HPhi uses MPI).
if(MPI_FOUND)
  add_definitions(-D__MPI)
endif(MPI_FOUND)
# komega_ss.F90 (Sakurai-Sugiura method) is a separate library in Komega because
# it needs LAPACK; HPhi links LAPACK anyway, so that it is built into this one.
set(SOURCES_KOMEGA komega_bicg.F90 komega_math.F90 komega_vals.F90 komega_ss.F90)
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
