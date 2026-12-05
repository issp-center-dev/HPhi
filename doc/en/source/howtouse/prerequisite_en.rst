.. highlight:: none

.. _Ch:Prerequisite:

Prerequisite
============

:math:`{\mathcal H}\Phi` requires the following packages:

 * C/fortran compiler (Intel, Fujitsu, GNU, etc. )
 * BLAS/LAPACK library (Intel MKL, Fujitsu, ATLAS, etc.)
 * MPI library (if you do not use MPI, this is not required).
 * ScaLAPACK library (if you do not use it for full diagonalization, this is not required).
 * MAGMA library (if you do not use it for full diagonalization, this is not required).
 * ELPA library (if you do not use it for full diagonalization, this is not required. The non-threaded variant is required: version 2021.11 or later for CPU execution, and a CUDA-enabled build of version 2023.11.001 or later for GPU execution).

.. tip::

 | **E.g. /Settings of Intel compiler**
 | When you use the Intel compiler, you can easily use the scripts attached to the compiler.
 | In the case of the bash in the 64-bit OS, write the following in your ``~/.bashrc``\:
 
 | ``source /opt/intel/bin/compilervars.sh intel64``
 | or
 | ``source /opt/intel/bin/iccvars.sh intel64``
 | ``source /opt/intel/mkl/bin/mklvars.sh``
 
 Please read the manuals of your compiler/library for more information.


MPI regression tests
--------------------

The symmetry and restart tests use Python 3.10 or later with NumPy.
The shell tests use POSIX utilities including ``awk``. To run the SpinGC
and Kondo time-evolution fixtures together, build with MPI and C OpenMP,
then run from the source directory:

.. code-block:: sh

   MPIRUN="mpiexec -np 4" OMP_NUM_THREADS=2 ctest --test-dir build \
     --output-on-failure -R '^symmetry_(spingc|kondo)_te$'

SpinGC supports 1, 4 and 16 ranks in this fixture. Kondo supports 1, 2, 4
and 16. CTest reports other positive rank counts as skipped. With multiple
threads, the SpinGC test checks the thread count reported by HPhi.

For FullDiag tests, ``HPHI_FD_REQUIRE_BACKENDS=LAPACK,ScaLAPACK,ELPA``
requires a successful numerical comparison using each listed backend.
Build with the corresponding libraries and use at least two ranks for
distributed backends. ``HPHI_FD_CASES=boundary`` selects the small symmetry
sectors in the sector FullDiag tests. The Spin sector has dimension 10.
The raw spinless test also exercises a grand-canonical basis of dimension 32.
