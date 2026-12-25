MPI Parallelization
===================

This section describes the MPI parallelization strategy used in :math:`{\mathcal H}\Phi`.

Overview
--------

:math:`{\mathcal H}\Phi` uses MPI to parallelize calculations across multiple processes.
The Hilbert space basis states are distributed among MPI processes,
and Hamiltonian matrix-vector multiplication :math:`\hat{H}|\psi\rangle` is performed in parallel.

Site Classification
-------------------

When using :math:`N_{\rm proc}` MPI processes for an :math:`N`-site system,
sites are classified into two categories:

**Local sites** (:math:`N_{\rm local}` sites)
  Sites whose quantum states are stored within each process.
  For these sites, basis state manipulations can be performed locally.

**Inter-process sites** (:math:`N_{\rm inter}` sites)
  Sites whose quantum states span multiple processes.
  Operations on these sites require MPI communication.

The relationship is:

.. math::
   N_{\rm local} = N - \log_2(N_{\rm proc})

.. math::
   N_{\rm inter} = \log_2(N_{\rm proc})

For example, with 4 MPI processes (:math:`N_{\rm proc}=4`) on an 8-site system,
we have :math:`N_{\rm local}=6` local sites and :math:`N_{\rm inter}=2` inter-process sites.

MPI Communication Patterns
--------------------------

Operations in the Hamiltonian are classified by the MPI communication they require:

**Local operations**
  Both sites involved in the operation are local sites.
  No MPI communication is needed.

**MPIsingle operations**
  One site is local, one site is inter-process.
  Requires MPI communication with one partner process.
  The communication partner (origin) is determined by:

  .. math::
     \text{origin} = \text{myrank} \oplus T_{\rm pow}[\text{site}]

  where :math:`\oplus` denotes XOR operation and :math:`T_{\rm pow}` is the power of 2 for each site.

**MPIdouble operations**
  Both sites are inter-process sites.
  Requires MPI communication, but the received data can be processed uniformly.
  The communication partner is:

  .. math::
     \text{origin} = \text{myrank} \oplus (T_{\rm pow}[\text{site}_1] + T_{\rm pow}[\text{site}_2])

Site numbering for nearest-neighbor spin exchange
-------------------------------------------------

In a spin-1/2 model with :math:`2^k` MPI processes, the rank fixes the spins
on the last :math:`k` sites. An off-diagonal Heisenberg exchange between two
of these sites acts only on ranks where their spins are opposite. Choosing
sites with no exchange bonds between them for the last :math:`k` indices can
therefore reduce the imbalance between ranks.

Consider the periodic :math:`4\times8` square lattice with nearest-neighbor
exchange and :math:`2S^z=0`. At 64 ranks the inter-process sites are 26–31.
With Standard mode numbering, 7 of the 64 bonds connect two of these sites.
Move original sites 0, 2, 9, 11, 16 and 18 to indices 26–31 in that order,
keeping the other sites in their original relative order. This leaves zero
bonds between inter-process sites and increases the number with one
inter-process endpoint from 10 to 24.

Download :download:`stan.in <../../../../samples/mpi_site_numbering/stan.in>`
and :download:`renumber_sites.py <../../../../samples/mpi_site_numbering/renumber_sites.py>`
to the same directory. This example uses the canonical spin-1/2 model.
Generate the definitions, apply the permutation and start a fresh Expert
mode calculation in the new directory.

.. code-block:: console

   $ mkdir standard
   $ (cd standard && HPhi -sdry ../stan.in)
   $ python3 renumber_sites.py standard reordered --high-sites 0 2 9 11 16 18
   $ (cd reordered && mpiexec -np 64 HPhi -e namelist.def)

The script applies the same permutation to the sites in the local-spin,
interaction, excitation and observable definitions. For example, old sites
0 and 1 become 26 and 0. The spin indices and exchange coupling retain their
values.

* In ``exchange.def``, ``0 1 0.5`` becomes ``26 0 0.5``.
* In ``greentwo.def``, ``0 0 0 1 1 1 1 0`` becomes ``26 0 26 1 0 1 0 0``.

The two columns of ``reordered/site-map.dat`` give the old and new site
numbers. To compare correlations with the original run or plot them on the
original lattice, look up each output site in the second column and use the
first column as its label. For two-body output, the site indices are in
columns 1, 3, 5 and 7. Eigenvectors, TPQ states and restart files also depend
on the basis ordering. Generate them with the numbering of the run that
will use them.

For a smaller check, set ``L = 4``, use 8 MPI ranks and move sites 0, 2 and 8
to the highest indices. Compare the CG ground-state energy and the relabeled
correlations with a run using the original definitions. For performance,
compare ``All mltply`` in ``output/CalcTimer.dat`` at the intended process count.
On the 4×8 lattice, this timer fell from 40.3 s to 28.9 s in a 20-step TPQ
run on 8 nodes with 8 MPI ranks and 16 threads per rank on each node.
See `issue #360 <https://github.com/issp-center-dev/HPhi/issues/360>`_.

Batched MPI Communication
-------------------------

To reduce MPI communication overhead, :math:`{\mathcal H}\Phi` groups multiple operations
that share the same communication partner (origin) into batches:

**Before optimization:**
  Each transfer/interaction term with inter-process sites calls ``MPI_Sendrecv`` individually.
  If :math:`N` terms share the same origin, :math:`N` separate communications occur.

**After optimization:**
  Terms with the same origin are grouped together.
  A single ``MPI_Sendrecv`` retrieves the required data,
  then all :math:`N` terms are processed locally.

This optimization is particularly effective for:

* 2D/3D lattice models where many hopping terms share the same communication partner
* Systems with many transfer terms between neighboring sites

The batched communication is implemented for:

* SpinlessFermion models (MPIsingle)
* Hubbard models (MPIsingle, MPIdouble; InterAll for HubbardGC only)
* Spin models (Exchange MPIsingle; SpinGC also batches PairLift)

In MPI builds, batched communication is enabled by default. No input-file
option is required. The optimization changes the communication/apply path for
supported inter-process terms, but it is designed to reproduce the same
numerical result as the conventional per-term MPI path.

.. note::

   **Limitation in Time-Evolution (TimeEvolution) mode**

   When using ``TETwoBody`` or step-dependent ``TEOneBody``
   (expert mode with ``NTEInterAllMax > 0`` or ``NTETransferMax > 0``),
   the MPI batched communication is automatically disabled and falls
   back to conventional per-term MPI communication.

   This is because the batched group structure is initialized once at
   program startup and cannot track interaction terms that are
   added or modified by ``MakeTEDTransfer``/``MakeTEDInterAll`` at each
   time-evolution step.

   Peierls substitution (AC Laser mode, ``PumpType = "AC Laser"``)
   only updates coefficients of existing transfer entries and can
   therefore benefit from batched communication.

Disabling batched communication
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Set the environment variable ``HPHI_MPI_NOBATCH=1`` to disable MPI
communication batching globally and fall back to the original per-term MPI
exchanges. This is intended for debugging and for verifying that the batched
optimization reproduces the unbatched result. It can also be used to compare
performance with the conventional path on a particular machine and input::

   export HPHI_MPI_NOBATCH=1
   mpirun -np 4 ./HPhi -e namelist.def

The active setting is reported at startup as ``MPI batching : ON`` or
``MPI batching : OFF``. The value is read on rank 0 and broadcast to all ranks,
so all processes always agree.

Distributed symmetry temporary-memory policy
--------------------------------------------

The distributed symmetry-basis path estimates the per-rank temporary-memory
peak for basis distribution, representative-directory batches, and
matrix-vector plan construction. By default, an estimate above 1 GiB per rank
prints a warning but does not stop the calculation.

The following environment variables accept unsigned decimal byte values:

* ``HPHI_SYMMETRY_MEMORY_WARN_BYTES`` sets the warning threshold. Its default
  is ``1073741824`` (1 GiB); ``0`` disables the warning.
* ``HPHI_SYMMETRY_MEMORY_LIMIT_BYTES`` sets an optional hard limit. Its default
  is ``0`` (unlimited). A nonzero value makes the calculation fail
  collectively before a tracked temporary-memory peak is allowed to exceed
  the limit.

For example, the following keeps the default warning threshold and sets a
4 GiB per-rank hard limit::

   export HPHI_SYMMETRY_MEMORY_LIMIT_BYTES=4294967296
   mpirun -np 4 ./HPhi -e namelist.def

Both values are read on rank 0 and broadcast to all ranks. They apply
consistently to the distribution, directory, and matrix-vector plan phases.
Allocation failures, integer-overflow checks, and MPI failures remain fatal
regardless of these settings.

The distributed sample sort initially selects 64 regular samples from every
nonempty MPI rank. A global sample count of 131,072 is a warning threshold,
not a hard limit. Above 2,048 nonempty ranks, HPhi reduces the samples per
rank; above 131,072 nonempty ranks, it continues with one sample per rank and
prints a warning from rank zero. Actual allocation and runtime memory-policy
checks still apply.

SpinlessFermion Off-diagonal Two-body Green's Function
------------------------------------------------------

For SpinlessFermion,
:math:`\langle c^\dagger_i c_j c^\dagger_k c_l \rangle`
with inter-process sites is supported in MPI paths for both
grand-canonical (GC) and canonical calculations.

This path applies the operator sequence on a global-bit representation and
keeps fermion-sign evaluation consistent across rank communication.

Behavior of MPI-required Tests (ctest)
--------------------------------------

The following tests require an MPI runtime environment:

* ``mpi_consistency_*`` (typically ``-np >= 2``)
* ``lanczos_*_mpidouble`` (typically ``-np = 16``)

If ``MPIRUN`` is not set, or the MPI rank requirement is not met,
these tests are reported as ``Skipped`` by ``ctest``.

Tests for spin-1 models (``*spinone*`` and
``mpi_consistency_threebody_generalspin``) require the number of MPI
ranks to be a power of 3, so they are selected separately (see the
example below).  Their rank conditions are:

* ``lobcg_spinone_chain_threebody``: runs in serial when ``MPIRUN`` is
  not set; with ``MPIRUN`` it runs only for 3^k ranks and is
  ``Skipped`` otherwise.
* ``mpi_consistency_threebody_generalspin`` and ``mpi_*_spinone``:
  MPI-only, exactly 3 ranks; ``mpi_*_spinone_np9``: MPI-only, exactly
  9 ranks.  ``Skipped`` for any other rank count or when ``MPIRUN`` is
  not set, so some of them are always skipped in a 3-rank run and
  others in a 9-rank run.
* The remaining ``*spinone*`` tests (Lanczos, FullDiag, validation) run
  in serial regardless of ``MPIRUN``.

Example:

.. code-block:: bash

   MPIRUN='mpirun -np 4 --oversubscribe' ctest -L consistency
   MPIRUN='mpirun -np 16 --oversubscribe' ctest -L batching
   MPIRUN='mpirun -np 3 --oversubscribe' ctest -R "spinone|threebody_generalspin"

Launcher for serial runs (``MPIRUNFC``)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Test scripts also run HPhi in serial mode, for example to generate
input files with ``-sdry`` or to compute a serial reference.  Such
invocations are prefixed with ``${MPIRUNFC}``, which is empty by
default.  On systems where an MPI-linked binary cannot be started
without a launcher (e.g. Slurm with ``srun``), set both variables:

.. code-block:: bash

   make test "MPIRUN=srun -n 4" "MPIRUNFC=srun -n 1"

When adding a new test, prefix serial HPhi invocations with
``${MPIRUNFC}`` and parallel ones with ``${MPIRUN}``.

Fermion Sign
------------

For fermionic systems (Hubbard, SpinlessFermion), the fermion sign arising from
operator anticommutation must be carefully handled during MPI communication.

The sign is computed using the ``SgnBit`` function, which counts the number of
occupied states between the creation and annihilation operators.
This sign is pre-computed during initialization and stored with each transfer group.

Process Number Requirements
---------------------------

The number of MPI processes must satisfy specific constraints:

**Hubbard/Kondo models:**
  Process number = :math:`4^n` (due to 4 states per site: empty, up, down, double)

**Spin-1/2 models:**
  Process number = :math:`2^n` (due to 2 states per site: up, down)

**General spin models:**
  Process number = product of :math:`(2S_i+1)` for inter-process sites

See :ref:`Subsec:CreatingExpert` for detailed instructions on setting process numbers.
