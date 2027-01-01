/* SPDX-License-Identifier: GPL-3.0-or-later */
/* Test-only, GNU Fortran x86_64 LP64 complex-return ABI.
 * LD_PRELOAD against dynamically linked reference BLAS/LAPACK only.
 * Artificially corrupt the real part of both complex dot products.
 * Not the exact OpenBLAS implementation or a substitute for SVE hardware. */
#include <complex.h>
#include <math.h>

static double complex bad_dot(const int *n, const double complex *x, const int *incx,
                              const double complex *y, const int *incy, int conjugate)
{
    double complex s = 0.0;
    double scale = 0.0;
    int i, ix = *incx < 0 ? (1-*n)* *incx : 0;
    int iy = *incy < 0 ? (1-*n)* *incy : 0;
    for (i=0; i<*n; ++i, ix+=*incx, iy+=*incy) {
        double complex p=(conjugate ? conj(x[ix]) : x[ix])*y[iy];
        s += p;
        scale += cabs(p);
    }
    return s + 0.125*scale;
}
double complex zdotc_(const int *n, const double complex *x, const int *incx,
                     const double complex *y, const int *incy)
{
    return bad_dot(n,x,incx,y,incy,1);
}
double complex zdotu_(const int *n, const double complex *x, const int *incx,
                     const double complex *y, const int *incy)
{
    return bad_dot(n,x,incx,y,incy,0);
}
