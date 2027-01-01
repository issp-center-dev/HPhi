/* SPDX-License-Identifier: GPL-3.0-or-later */
#ifndef HPHI_BLAS_CHECK_H
#define HPHI_BLAS_CHECK_H

/* All ranks must call once, after MPI initialization and before calculations.
 * Returns 0 on success, nonzero on every rank if any rank fails.
 * No solver output is written; failures are diagnosed on stderr. */
int HPhiBlasCheckAllRanks(void);

#endif
