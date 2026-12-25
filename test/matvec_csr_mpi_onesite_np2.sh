#!/bin/sh
# MatvecMode 1 with 2 MPI processes and one-site inter-process terms; see
# matvec_csr_mpi_onesite.sh. Registered as exact:2.
NP=2; export NP
exec /bin/sh "$(dirname "$0")/matvec_csr_mpi_onesite.sh"
