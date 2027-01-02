.. highlight:: none

Parameters for the numerical condition
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

*  ``2S``

   **Type :** Positive integer (``1`` as a default)

   **Description :** The :math:`2 S` at each site in the localized spin
   system is specified. (E.g. ``1`` for the :math:`1/2` system)

*  ``Solver``, ``ExpecMode``

   For ``method = "FullDiag"``, ``Solver`` selects the diagonalization
   backend (0 LAPACK, 1 ScaLAPACK, 2 MAGMA, 3 ELPA). ``ExpecMode``
   selects the observable kernel (0 serial, 1 state-parallel, 2 trace).
   Modes 1 and 2 require ScaLAPACK or ELPA and use mode 0 on one process.
   For example, use ``Solver = 1`` and ``ExpecMode = 1`` with a
   ScaLAPACK build. Omitting the keywords keeps the existing backend
   selection and the default observable mode 0. See :ref:`Subsec:calcmod`.

*  ``Restart``

   **Type :** String (choose from ``"None"``, ``"Restart_out"``,
   ``"Restart_in"``, ``"Restart"``. ``"None"`` as a default)

   **Description :** The condition of the restart is specified.
   ``"None"`` for omitting file IOs for the restart, ``"Restart_out"``
   for starting calculation from scratch and generating a restart-file
   after the calculation finishes, ``"Restart_in"`` for starting
   calculation with the restart-file generated in the previous run,
   ``"Restart"`` for ``"Restart_out"`` + ``"Restart_in"``.

   CG, mTPQ, cTPQ and TimeEvolution use v3 continuation checkpoints in raw
   and ``TransSym`` bases. v3 permits a different MPI process count and sector
   metadata layout 0/1 changes. State import through
   ``EigenVecIO="In"`` starts a new evaluation or time grid and is not solver
   continuation. Lanczos/spectrum restart remains a separate legacy path.

*  ``CheckpointInterval``

   **Type :** Non-negative integer less than ``INT_MAX`` (default: omitted,
   equivalent to ``0``)

   **Description :** Periodic v3 checkpoint interval for CG, mTPQ and cTPQ.
   Zero writes only at the end. A positive value requires ``Restart_out`` or
   ``Restart``. TimeEvolution uses ``OutputInterval`` instead. Standard mode
   writes this expert parameter only when it is specified.

*  ``RestartSourceRanks``

   **Type :** Non-negative integer less than ``INT_MAX`` (default: omitted,
   equivalent to ``0``)

   **Description :** Expected process count in restart or imported vector
   files. For legacy raw files, zero means the current count and a rank-changing
   read requires the saved count explicitly. v3 and sector v1/v2 files are
   self-describing and redistribute automatically. v3 continuation ignores
   this parameter and uses each manifest row. For v3 and sector v1/v2 state
   import, a positive value is optional but must match the header. Standard
   mode writes this parameter only when specified.

*  ``Lanczos_max``

   **Type :** Positive integer (default value: ``2000``)

   **Description :** The upper limit of the Lanczos/LOBCG/BiCG step and
   the number of steps for TPQ/Time=evolution are specified with this
   parameter. For v3 continuation this is an absolute total/final bound;
   lowering it below the saved next step produces a valid no-op evaluation.
   Legacy CG and Lanczos retain their historical additional-step meaning.
   For a continued BiCG spectrum (``CalcSpec`` = ``"Restart_in"`` or
   ``"Restart"``) it is also the maximum number of additional iterations.

*  ``initial_iv``

   **Type :** Integer (default value: ``-1``)

   **Description :** An initial vector is specified with this parameter.

   *  Lanczos method

      *  For the canonical ensemble and ``initial_iv`` :math:`\geq 0`

         The non-zero components of an initial vector are specified with
         this parameter.

      *  For the grand canonical ensemble or ``initial_iv`` :math:`< 0`

         The seed of the random generator is given by this parameter and
         the random vector is used as the initial vector.

   *  TPQ method

      The seed of the random generator is given by this parameter and
      the random vector is used as the initial vector.

   See :ref:`Ch:Algorithm` for details of setting an
   initial vector.

*  ``exct``

   **Type :** Positive integer (default value: ``1``)

   | **Description :** The number of eigenvectors obtained from the
     ground energy by the Lanczos method are specified.
   | When exct=2, the eigenvector of the first-excited state is
     obtained. When ``method="CG"``, the number of states to be
     calculated is specified.

   **Note**: The condition ``nvec`` :math:`>=` ``exct`` must be
   satisfied.

*  ``LanczosEps``

   **Type :** Positive integer (default value: ``14``)

   **Description :** The convergence criterion for the Lanczos method is
   specified with this parameter. If the relative change in the target
   eigenvalue (absolute change at zero) falls below
   :math:`10^{- {\tt LanczosEps}}`, the Lanczos step will finish. For ``method="CG"``, see
   :ref:`cg-correlation-convergence` for the residual criterion and an
   example of checking the observables.

*  ``LanczosTarget``

   **Type** Integer (default ``2``)

   For ordinary Lanczos calculations this selects the zero-based index
   of the eigenvalue monitored for convergence. It is raised to at least
   ``exct`` and capped at the last available level. See
   :ref:`ModPara <Subsec:modpara>`.

*  ``LargeValue``

   **Type :** Double (the default value is provided below)

   **Description :** In mTPQ this is :math:`l` in
   :math:`l-{\mathcal H}/N_s`, an energy scale per site. Standard mode
   estimates the default from the sum of the magnitudes of the Hamiltonian
   coefficients divided by the number of sites.
   In the cTPQ calculation, ``LargeValue`` is used as :math:`\Delta\tau=1/LargeValue`.
   The definition of :math:`\Delta\tau` is explained in :ref:`Ch:algorithm`.
   The CG method also uses ``LargeValue`` when diagonal preconditioning is
   enabled in the expert-mode input. For N-body terms added after input
   generation, see :ref:`the CG settings for NBodyInterAll <nbodyinterall_cg>`.

*  ``NumAve``

   **Type :** Positive integer (default value: ``5``)

   **Description :** (Only for TPQ) The number of independent runs for
   the TPQ method is specified with this parameter.

*  ``ExpecInterval``

   **Type :** Positive integer (default value: ``20``)

   | **Description :** (Only for TPQ) The interval of calculating
     correlation functions in the TPQ iteration is specified.
   | **Note:** A small interval increases the time cost of calculations.

*  ``OutputMode``

   **Type :** Choose from ``"none"``, ``"correlation"``, and ``"full"``
   (``correlation`` as default)

   **Description :** Indices of correlation functions are specified with
   this keyword. ``"none"`` indicates correlation functions will not be
   calculated. When ``outputmode="correlation"``, the correlation
   function supported by the utility ``fourier`` is computed. For more
   details, see the document in ``doc/fourier/``. If ``"full"`` is
   selected, :math:`\langle c_{i \sigma}^{\dagger}c_{j \sigma'} \rangle`
   is computed at all :math:`i, j, \sigma, \sigma'`, and
   :math:`\langle c_{i_1 \sigma_1}^{\dagger}c_{i_2 \sigma_2} c_{i_3 \sigma_3}^{\dagger}c_{i_4 \sigma_4} \rangle`
   is computed at all
   :math:`i_1, i_2, i_3, i_4, \sigma_1, \sigma_2, \sigma_3, \sigma_4`.

   In a spin system, the indices are specified as those of the
   Bogoliubov representation (see :ref:`Sec:sec_bogoliubov_rep` ).

*  ``InitialVecType``

   **Type :** Character (choose from ``"C"``, ``"R"``. ``"C"`` as a
   default)

   **Description :** The type of the initial eigenvector is specified.
   ``C`` for the complex number, and ``R`` for the real number.

*  ``EigenVecIO``

   **Type :** String (choose from ``"None"``, ``"Out"``, ``"In"``.
   ``"None"`` as a default)

   **Description :** The I/O of the eigenvector is specified. ``"None"``
   for omitting the IO of the eigenvector, ``"Out"`` for writing the
   eigenvector to a file, ``"In"`` for reading the eigenvector from a
   file and using it in the subsequent calculation (such as the Green’s
   function).

*  ``HamIO``

   **Type :** String (choose from ``"None"``, ``"Out"``, ``"In"``.
   ``"None"`` as a default)

   | **Description :** (Only used in Full Diag mode) 
   | The I/O of the Hamiltonian is specified.
   | ``None``: not output Hamiltonian.
   | ``Out``: output Hamiltonian.
   | ``Iut``: Input Hamiltonian.

*  ``OutputExcitedVec``

   **Type :** String (choose from ``"None"`` or ``"Out"``.
   ``"None"`` as a default)

   | **Description :**  (Only used in the mode to calculate dynamical green's functions)
   | The mode to output the excited vector is specified.
   | ``None``: not output the excited vector.
   | ``Out``: output the excited vector.

.. raw:: latex

   \newpage

.. _cg-correlation-convergence:

Checking CG convergence near closely spaced levels
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

For the ``exct`` requested states, let :math:`v_j` and :math:`\theta_j` be
the current normalized vectors and Ritz values. CG stops when

.. math::

   \max_j \|H v_j-\theta_j v_j\|_2
   < 10^{-\mathrm{LanczosEps}/2}\max(1,\max_j |\theta_j|).

The CG step file reports the maximum residual and the threshold at each
iteration. When the next level is close to the last requested one, a small
residual can give accurate energies while the corresponding eigenvector
still mixes the two states. Request an additional state, increase
``LanczosEps``, and compare the energy **and the observable of interest for
the same state**. Increase ``Lanczos_max`` if the run reaches the iteration
limit. For an exactly degenerate multiplet, individual eigenvectors can
rotate within its subspace. Compare a sum over the multiplet or resolve the
states using another conserved quantity.

The :download:`ring input generator <../../../../../samples/cg_convergence/make_ring.py>`
prepares eight free spinless fermions on a 16-site ring at momentum
:math:`2\pi\times4/16`. With ``HPhi`` on your PATH, compare three runs in
new directories:

.. code-block:: sh

   python3 make_ring.py three --states 3 --precision 16
   python3 make_ring.py four --states 4 --precision 16
   python3 make_ring.py tight --states 4 --precision 18
   export OMP_NUM_THREADS=2 HPHI_SYMMETRY_BASIS_LAYOUT=replicated
   for dir in three four tight; do
     (cd "$dir" && mpiexec -n 3 HPhi -e names.def) || break
     awk '$1=="State" {s=$2} $1=="Energy" && s==2 {print $2}' "$dir/output/zvo_energy.dat"
     awk '{print $9, $10}' "$dir/output/zvo_cisajscktalt_eigen2.dat"
   done

The commands print the third state's energy and the real and imaginary
parts of :math:`\langle n_9 n_{13}\rangle`. The exact third energy is
:math:`-7.70699673066295`, only :math:`2.8711\times10^{-4}` below the fourth.
The third state occupies momenta :math:`2\pi m/16` with
:math:`m=0,1,8,9,11,12,13,14`. Sites 9 and 13 are neighbors on this ring,
so Wick's theorem gives :math:`(8/16)^2-|\sum_m e^{2\pi i m/16}/16|^2
=0.198683315685375`. Compare all three runs with these references to see
how block size and tolerance affect the density correlation.

In one three-rank run the third energy agreed within :math:`5\times10^{-14}`
in all three cases. The absolute errors of the density correlation were
:math:`1.17\times10^{-7}`, :math:`1.61\times10^{-9}` and
:math:`3.15\times10^{-10}`, respectively. The last digits can vary with the build.
