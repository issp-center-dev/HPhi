/* SPDX-License-Identifier: GPL-3.0-or-later */
#include "blas_check.h"
#include <stdio.h>
#include <stdlib.h>
#ifdef MPI
#include <mpi.h>
#endif

int main(int argc, char **argv)
{
  int result, rank=0;
#ifdef MPI
  MPI_Init(&argc, &argv);
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
#else
  (void)argc;
  (void)argv;
#endif
  result = HPhiBlasCheckAllRanks();
#ifdef MPI
  if (result) MPI_Abort(MPI_COMM_WORLD, EXIT_FAILURE);
  MPI_Finalize();
#endif
  if (!result && rank == 0) puts("BLAS/LAPACK self-check passed");
  return result ? EXIT_FAILURE : EXIT_SUCCESS;
}
