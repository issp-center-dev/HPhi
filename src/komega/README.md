# Bundled Komega library

The Fortran sources and headers in this directory are verbatim copies of
files in `src/` of Komega, https://github.com/issp-center-dev/Komega,
at release 3.0.0 (tag `v3.0.0`, commit `b61688e`), except `komega_bicg.F90`
and `komega.h`, which are those of the upstream pull request #59
(`komega_bicg_getresidual` returns `DBL_MAX` as long as no residual vector
has been computed since `komega_bicg_init`; not in a release yet). Do not
edit them here: change them upstream and copy the new version (and update
the version above).

| File | Content |
|---|---|
| `komega_bicg.F90` | shifted BiCG |
| `komega_math.F90`, `komega_vals.F90` | inner products (BLAS, MPI reductions), module variables |
| `komega_ss.F90` | Sakurai-Sugiura method |
| `komega_kpm.F90` | kernel polynomial method |
| `komega_expm.F90`, `komega_expm_wrap.h` | Krylov-subspace time evolution and its C convenience layer |
| `komega_bbicg.F90` | shifted block BiCG |
| `komega.h` | C prototypes |

`CMakeLists.txt` and `makefile_komega` belong to HPhi.

Differences from the upstream build:

- Not bundled: `komega_cg_r.F90`, `komega_cg_c.F90`, `komega_cocg.F90` and
  `komega_wrap.h`. `komega.h` declares `komega_cg_r_*`, `komega_cg_c_*` and
  `komega_cocg_*` all the same; they do not exist in this library.
- Upstream builds `libkomega` (BLAS only) and, because they need LAPACK,
  the separate `libkomega_ss`, `libkomega_expm` and `libkomega_block`. Here
  all of them are one library, `komega`, linked with LAPACK.
- The sources are compiled with `-D__NO_ZDOT` (no BLAS functions returning
  a complex value) and, in an MPI build, with `-D__MPI`.
