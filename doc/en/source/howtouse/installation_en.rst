Installation
============

Install CMake, C99 and Fortran compilers, BLAS and LAPACK. MPI is
optional. Download the HPhi release archive from
`GitHub Releases <https://github.com/issp-center-dev/HPhi/releases>`_.
It includes StdFace and the PDF manuals. GitHub's automatic source
archives omit the StdFace submodule.

.. parsed-literal::

   tar xzf HPhi-|release|.tar.gz
   cd HPhi-|release|
   mkdir build && cd build
   cmake .. -DCMAKE_BUILD_TYPE=Release
   cmake --build . --parallel 4
   ./src/HPhi -v

To disable MPI explicitly, add ``-DENABLE_MPI=OFF`` to the configuration
command. Use a separate build directory for each compiler configuration.

To use ScaLAPACK library for full diagonalization, the cmake option ``-DUSE_SCALAPACK=ON`` is needed.
To use ELPA library for full diagonalization, the cmake option ``-DUSE_ELPA=ON`` is needed
(ELPA requires ScaLAPACK and MPI; ``USE_SCALAPACK`` is enabled automatically).
If ELPA is installed in a non-standard path, specify its location via ``-DELPA_ROOT=/path/to/elpa``
(individual overrides ``ELPA_INCLUDE_DIR``/``ELPA_LIBRARY`` are also supported).

.. note::

   Platform notes for ELPA builds (verified on an AMD EPYC + Mellanox
   InfiniBand cluster with Intel oneAPI 2022 / Intel MPI 2021.7; both
   issues were actually encountered and diagnosed on the ISSP
   supercomputer kugui):

   * On CPUs **without AVX-512** (e.g. AMD EPYC Rome/Milan), configure
     ELPA itself with ``--disable-avx512 --disable-avx512-kernels``.
     ELPA compiles AVX-512 kernels regardless of the build host and its
     runtime kernel selection may pick one, crashing with an illegal
     instruction (SIGILL) inside the 2-stage solver
     (``single_hh_trafo_*_AVX512_*``) for larger matrices, while small
     matrices (1-stage path) appear to work.
   * With **Intel MPI** on Mellanox (mlx/UCX provider), multi-rank
     FullDiag runs with ``ExpecMode`` 1 or 2 may deadlock in the
     observable-collection step (``MPI_Gatherv``) with the default
     tuned algorithm. Set ``I_MPI_ADJUST_GATHERV=3`` (works multi-node)
     or ``I_MPI_FABRICS=shm`` (single node only) as a workaround.

Configuration files in ``config/`` can select a compiler, for example
``cmake .. -DCONFIG=gcc`` for GCC or ``cmake .. -DCONFIG=intel`` for
Intel compilers.

.. tip::

   For a Git checkout, run ``git submodule update --init --recursive``
   in the repository root to obtain the matching StdFace revision.
   CMake also runs this command by default in a checkout. For a separate
   copy, pass ``-DSTDFACE_DIR=/path/to/StdFace`` when configuring HPhi.

BLAS/LAPACK numerical self-check
--------------------------------

HPhi performs a numerical smoke test of the linked CPU LAPACK routines
``ZHEEV`` and ``ZHEEVD`` once at the start of each calculation, on every MPI
rank, before generating calculation output. It compares known eigenvalues,
residuals and orthogonality of small complex Hermitian matrices using
independent scalar arithmetic. If any rank fails, the job terminates with
a nonzero status even when LAPACK returned ``INFO=0``. The diagnostic
identifies the rank, routine and failed check. Version queries and standard
dry runs do not run the test.

On some aarch64 CPUs the OpenBLAS 0.3.26/0.3.27 ``armv8sve`` kernel returns
incorrect complex inner products. This can cause LOBCG divergence or
silently wrong complex full-diagonalization energies.
See `HPhi #455 <https://github.com/issp-center-dev/HPhi/issues/455>`_
and `Komega #54 <https://github.com/issp-center-dev/Komega/issues/54>`_.
Use OpenBLAS 0.3.28 or later (the reported inner-product defect was fixed),
or set the following before launching HPhi on compatible ARM OpenBLAS
installations:

.. code-block:: bash

   export OPENBLAS_CORETYPE=ARMV8
   ctest -R '^unittest_blas_check' --output-on-failure

Run the test on the actual calculation nodes, using the same executable,
libraries, MPI launcher and thread environment as the production job.
A successful build-host test does not prove correctness on another CPU.
The startup check does not change the selected kernel or guarantee all
matrix sizes, BLAS operations, distributed ScaLAPACK/ELPA solvers, or
MAGMA/GPU kernels. Run the relevant backend regression tests separately.
