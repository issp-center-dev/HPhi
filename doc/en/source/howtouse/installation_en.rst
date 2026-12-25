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
