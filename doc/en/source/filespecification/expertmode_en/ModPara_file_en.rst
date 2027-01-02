.. highlight:: none

.. _Subsec:modpara:

ModPara file
-----------------

| This file determines the parameters for calculation. The file format
  is as follows.

::

    --------------------
    Model_Parameters   0
    --------------------
    VMC_Cal_Parameters
    --------------------
    CDataFileHead  zvo
    CParaFileHead  zqp
    --------------------
    Nsite          16   
    Ncond          16    
    2Sz            0 
    Lanczos_max    1000 
    initial_iv     12   
    exct           1    
    LanczosEps     14   
    LanczosTarget  2    
    LargeValue     12   
    NumAve         5    
    ExpecInterval  20   

.. _file_format_2:

File format
~~~~~~~~~~~

*  Lines 1-4: Header

*  Line 6: [string01] [string02]

*  Lines 7-8: Header

*  Lines 9- : [string01] [int01].

.. _parameters_2:

Parameters
~~~~~~~~~~

*  [string01]

   **Type :** String

   **Description :** Select a word from keywords.

*  [string02]

   **Type :** String (a blank parameter is not allowed)

   **Description :** Set a header for output files.

*  [int01]

   **Type :** Int (a blank parameter is not allowed)

   **Description :** A parameter that is correlated with a keyword.

.. _use_rules_2:

Use rules
~~~~~~~~~

*  From Line 9: After setting keywords at [string 01], a half-width
   blank is needed for setting a parameter

*  All the parameters are needed and the order for the parameters is
   fixed

 

.. _keywords_and_parameter_1:

Keywords and parameters
~~~~~~~~~~~~~~~~~~~~~~~

In the following, common parameters and parameters for each method are
shown.

 

Common parameters
~~~~~~~~~~~~~~~~~

*  ``CDataFileHead``

   **Type :** String (a blank parameter is not allowed)

   **Description :** A header for output files. For example, the output
   filename for one-body Green’s function becomes
   "**xxx_Lanczos_cisajs.dat**" (xxx are the characters set by
   ``CDataFileHead``).

*  ``CheckpointInterval``

   **Type :** Int (non-negative, less than ``INT_MAX``; default value: 0)

   **Description :** Period between v3 continuation checkpoints for CG,
   mTPQ and cTPQ. Zero writes only the terminal checkpoint. A positive value
   requires ``ReStart=1`` or 2. TimeEvolution does not use this parameter;
   it uses ``OutputInterval``.

*  ``RestartSourceRanks``

   **Type :** Int (non-negative, less than ``INT_MAX``; default value: 0)

   **Description :** Expected MPI process count in restart/import files.
   Zero means the current process count for a legacy raw file. When a legacy
   raw file set is read with a different process count, this parameter is
   mandatory and gives the number of saved rank files; all files, including
   files for empty ranks, must be present. v3 and sector v1/v2 files describe
   their saved count themselves and are redistributed automatically. v3
   continuation ignores this parameter and uses the count in each manifest
   row; this permits a partially migrated TPQ/cTPQ run to combine v3 and
   legacy samples. For v3 and sector v1/v2 state import, the parameter is
   optional, but a positive value must match the count in the header.

*  ``Nsite``

   **Type :** Int (positive integer)

   **Description :** The number of sites.

*  ``Ncond``

   **Type :** Int (positive integer)

   **Description :** The number of conduction electrons (not used in
   grand canonical ensemble).

*  ``2Sz``

   **Type :** Int (positive integer)

   **Description :** The total value of :math:`2S_z` (not used in grand
   canonical ensemble). For conservation of :math:`S_z` in the case of
   ``CalcModel`` = 0 (fermion Hubbard model) or 2 (Kondo lattice model),
   set ``Ncond``. For ``CalcModel`` = 0, giving ``Ncond`` **without** ``2Sz``
   selects the ``HubbardNConserved`` model, which fixes the electron number
   while leaving :math:`S_z` free; this is the sector used by the
   single-excitation off-diagonal (bra-ket) dynamical Green's function for
   2Sz-nonconserving (cross-spin) systems.

*  ``ParticleParity``

   **Type :** Int (0, 1 or -1)

   **Description :** For a HubbardGC or SpinlessFermionGC symmetry sector
   (``TransSym``), selects all particle numbers (0, default), even :math:`N`
   (1) or odd :math:`N` (-1). Other values, and a nonzero value without
   ``TransSym`` or with another model, are rejected.

*  ``SpinFlipParity``

   **Type :** Int (0, 1 or -1)

   **Description :** For a spin-one-half SpinGC sector, or a Spin sector with
   ``2Sz=0`` (``TransSym``), selects the eigenvalue :math:`p=+1` (1) or
   :math:`p=-1` (-1) of the global spin flip
   :math:`P_x=\prod_i\sigma^x_i`; 0 (default) does not use :math:`P_x`.
   Other values, and a nonzero value without ``TransSym``, with another model
   or with :math:`S_z\neq 0`, are rejected. See :ref:`Subsec:TransSymSpinFlip`.

*  ``initial_iv``

   **Type :** Int

   **Description :** An initial vector is specified with this parameter.

   *  Lanczos method

      *  For canonical ensemble and ``initial_iv`` :math:`\geq 0`

         The non-zero components of an initial vector are specified with
         this parameter.

      *  For grand canonical ensemble or ``initial_iv`` :math:`< 0`

         The seed of the random generator is given by this parameter and
         the random vector is used as the initial vector.

   *  TPQ method

      The seed of the random generator is given by this parameter and
      the random vector is used as the initial vector.

   See :ref:`Ch:algorithm` for details of setting an
   initial vector.

*  ``CalcHS``

   **Type :** Int (positive integer)

   **Description :** Selects the algorithm used to enumerate the
   restricted Hilbert space with the specified quantum number.
   If ``CalcHS=1``, an efficient algorithm based on bit manipulation
   is used (details are given in
   http://www.pasums.issp.u-tokyo.ac.jp/wp-content/themes/HPhi/media/develop/tips.pdf [in Japanese]).
   If ``CalcHS=2``, an alternative enumeration path is taken that can
   be useful for some large-sector cases by avoiding the full
   ``sdim = 2^Nsite`` outer loop of ``CalcHS=1``; note, however, that
   the current implementation still allocates the auxiliary index
   arrays (``list_2_1``, ``list_2_2``, ``list_jb``) at size ``O(sdim)``
   and uses an additional ``O(idim_max)`` temporary sort buffer for
   the Hubbard branch, so it is not a memory-only large-system fix.
   ``CalcHS=2`` is currently available only for the ``Hubbard`` and
   ``HubbardNConserved`` models; passing it with any other model
   (e.g. ``Kondo``, ``Spin``) results in an explicit error. Default
   value is 1.

 

Lanczos method
~~~~~~~~~~~~~~

*  ``Lanczos_max``

   **Type :** Int (positive integer)

   **Description :** The maximum number of Lanczos steps in the
   calculation. When the convergence within the specified accuracy is
   satisfied, the calculation is completed before a step reaches
   ``Lanczos_max``. For a legacy Lanczos restart, ``Lanczos_max`` is the
   number of **additional** steps after the saved step, not an absolute
   final step.

*  ``exct``

   **Type :** Int (positive integer)

   **Description :** An integer for setting the number of eigenvectors
   obtained from the ground energy by the Lanczos method.

*  ``LanczosEps``

   **Type :** Int (positive integer)

   **Description :** An integer for judging the convergence of the
   Lanczos method. The iteration converges when the relative change in
   the target eigenvalue (absolute change at zero) is less than
   :math:`10^{-\mathrm{LanczosEps}}`.

*  ``LanczosTarget``

   **Type** Non-negative integer

   In the ordinary basis this is the zero-based index of the Ritz value
   monitored for convergence. HPhi raises values below ``exct`` to ``exct``
   and caps the index at the last available level. For example, with
   ``exct 1`` and at least three levels, ``LanczosTarget 2`` monitors
   the third eigenvalue. The requested state is still the ground state.

 

CG method
~~~~~~~~~

*  ``PreCG``

   **Type :** Int (0 or 1, default 0)

   **Description :** Set to 1 to enable diagonal preconditioning in
   LOBPCG, or 0 to disable it. With preconditioning enabled,
   ``LargeValue`` sets the energy scale per site used in the shift.
   See :ref:`CG calculations with added N-body terms <nbodyinterall_cg>`.

*  ``exct``

   **Type :** Int (positive integer)

   **Description :** The number of eigenvectors is specified.

*  ``Lanczos_max``

   **Type :** Int (positive integer)

   **Description :** The maximum number of iteration steps in the
   calculation. When the convergence within the specified accuracy is
   satisfied, the calculation is completed before a step reaches
   ``Lanczos_max``. For a legacy LOBPCG restart, ``Lanczos_max`` is the
   number of **additional** iterations after the saved point. For a v3 CG
   continuation it is the absolute final iteration label. If it is below the
   saved next label, HPhi evaluates the restored vectors without iteration;
   this upper-limit no-op does not assert current convergence.
   In the BiCG calculation of a spectrum, ``Lanczos_max`` is the maximum number
   of iterations of one run; in a continuation (``CalcSpec`` 4 or 5 in
   :ref:`the CalcMod file <Subsec:calcmod>`) these are **additional**
   iterations after the saved ones.

*  ``LanczosEps``

   **Type :** Int (positive integer)

   **Description :** CG checks the largest residual against an
   energy-scaled threshold. For the formula and a worked example, see
   :ref:`cg-correlation-convergence`.

 

TPQ (mTPQ/cTPQ) method
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

*  ``Lanczos_max``

   **Type :** Int (positive integer)

   **Description :** The total number of TPQ steps is specified with
   this parameter. This remains an absolute total step count during a
   TPQ/cTPQ restart. A value at or below the saved next step is a valid no-op:
   HPhi evaluates the restored state without appending time-series rows or
   rewriting the checkpoint.

*  ``LargeValue``

   **Type :** Double

   **Description :** An integer giving :math:`l` of 
   :math:`l-{\mathcal H}/N_{s}` used in the mTPQ method.
   In the cTPQ method,  :math:`l` is used as the width of the imaginary-time evolution, i.e.,
   :math:`\Delta\tau=1/l`. See :ref:`Ch:algorithm` for the details of the cTPQ method.

*  ``NumAve``

   **Type :** Int

   **Description :** An integer giving the number of independent runs
   for the TPQ method.

*  ``ExpecInterval``

   **Type :** Int

   | **Description :** An integer giving the interval steps of
     calculating the correlation functions in the TPQ method.
   | **Note:** A small interval increases the time cost of calculations.

*  ``ExpandCoef``

   **Type :** Int (positive integer)

   **Description :** An integer giving the expansion order :math:`n_{\rm max}` for
   cTPQ method;

   .. math:: U(\Delta\tau) = \sum_{n=0}^{n_{\rm max}}\frac{1}{n!}\left(-\frac{\Delta\tau}{2}\mathcal{H}\right)^n .

   See :ref:`Ch:algorithm` for the details of the cTPQ method.


 

Calculating dynamical Green’s functions
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

*  ``OmegaOrg``

   **Type :** Complex

   **Description :** The center value of the frequency. Specify the real
   and imaginary parts in that order separated by a space, and if there
   is no imaginary part, the real part of the frequency is only given.

*  ``OmegaIm``

   **Type :** Double

   **Description :** The imaginary part of the frequency. When
   ``OmegaOrg`` is defined in a ``modpara`` file, ``OmegaIm`` is added
   to the imaginary value of ``OmegaOrg``.

*  ``OmegaMin``

   **Type :** Complex

   **Description :** The lower limit of the frequency from ``OmegaOrg``.
   Specify the real and imaginary parts in that order separated by a
   space, and if there is no imaginary part, the real part of the
   frequency is only given.

*  ``OmegaMax``

   **Type :** Complex

   **Description :** The upper limit of the frequency from 
   ``OmegaOrg``. Specify the real and imaginary parts in that order
   separated by a space, and if there is no imaginary part, a real part
   of the frequency is only given.

   For a :ref:`FullDiag spectrum <fulldiag-spectrum>`, both ``OmegaMin``
   and ``OmegaMax`` must be present in ModPara.

*  ``NOmega``

   **Type :** Positive integer less than ``INT_MAX`` (default 1000).
   The Sakurai-Sugiura method uses ``SSNumQuad`` and ignores ``NOmega``.

   **Description :** The integer for defining the step size of the
   frequency :math:`\Delta \omega = (` ``OmegaMax`` -
   ``OmegaMin`` :math:`)/N_{\omega}`. The frequency is given by
   :math:`z_n=` ``OmegaOrg``\ :math:`+`\ ``OmegaMin``\ :math:`+ \Delta \omega \times n`.

*  ``SpectrumLoopExct``

   **Type :** Int (default value: 0)

   **Description :** The number of eigenstates over which the dynamical
   Green's function calculation loops internally. When this value is
   :math:`N>0`, the spectrum calculation reads the eigenvectors
   ``eigenvec_0`` ... ``eigenvec_``\ :math:`(N-1)` in turn (so the
   ``SpectrumVec`` keyword must give the *base* name shared by all of
   them, e.g. ``zvo_eigenvec``), uses each eigen-energy :math:`E_n`
   (read from ``**_energy.dat``) as the real part of the spectral shift
   ``OmegaOrg`` for that state (the imaginary part of the shift is kept),
   and writes one ``**_DynamicalGreen_``\ :math:`n`\ ``.dat``
   per eigenstate. This computes the spectra of the
   :math:`N` lowest eigenstates in a single run (typically used to
   assemble a finite-temperature, Boltzmann-weighted spectrum) instead
   of one run per eigenstate. :math:`N` must not exceed the number of
   computed eigenstates ``exct``. The value :math:`0` (default) keeps
   the conventional behavior in which a single eigenvector specified by
   ``SpectrumVec`` is used. This mode requires ``CalcSpec=Normal`` and
   is incompatible with ``OutputExVec=1`` (the per-state excited vectors
   would overwrite one another).

   In a numbered ``**_energy.dat`` file, ``State`` indices must run from
   zero without gaps, with one finite ``Energy`` value per state. Files
   with only unnumbered energy entries remain supported. Before writing
   spectra, HPhi checks that the eigenvector files exist on every rank
   for the requested states and all states in their projection windows.
   For example, when ``SpectrumLoopExct 2`` selects states 0 and 1, the
   vector for state 2 is also required if it lies in the window of state 1.

   The example script ``tool/finite_T_spectrum.py`` uses this loop for a
   single ket and bra. Set its ``exct`` to the number of states to average
   and ``T_list`` to the desired positive temperatures. The script uses
   the same states for the Boltzmann sum and its normalization. It checks
   the new spectra and frequency grids before replacing the per-state files.
   A failed run can leave earlier results on disk. Check the exit status.

*  ``SpectrumNumOp``

   **Type :** Int (default value: 1)

   **Description :** The number of excitation operator sets (single or pair
   excitations) evaluated in one ``SpectrumLoopExct`` run. When this value is :math:`M>1`, each
   eigenvector is read only once per eigenstate and the spectra for all
   :math:`M` operator sets are computed from it (operators looped inside the
   eigenstate loop), which avoids re-reading the eigenvectors for every
   operator. Operator set ``0`` is taken from the ``SingleExcitation`` file in
   the namelist; sets ``1`` ... :math:`(M-1)` are read from
   ``single_ex_1.def`` ... ``single_ex_``\ :math:`(M-1)`\ ``.def`` in the run
   directory. With ``PairExcitation`` instead of ``SingleExcitation``, set ``0``
   is taken from the ``PairExcitation`` file and sets ``1`` ... :math:`(M-1)`
   from ``pair_ex_1.def`` ... ``pair_ex_``\ :math:`(M-1)`\ ``.def`` (same format
   as the ``PairExcitation`` file). All sets must map to the **same** Hilbert sector (same change of
   electron number / spin), which is checked at run time. The output for set
   :math:`m` and eigenstate :math:`n` is written to
   ``**_DynamicalGreen_``\ :math:`n`\ ``_``\ :math:`m`\ ``.dat``. This option
   is only effective together with ``SpectrumLoopExct``\ :math:`>0` and requires
   either ``SingleExcitation`` or ``PairExcitation`` (not both). On its own (single bra) it
   produces diagonal spectra; to combine the operator sets with off-diagonal
   (bra) operators, enable ``SpectrumNumBra``\ :math:`>1` so that the ket and bra
   sets compose. The default :math:`1` keeps the single-operator behavior.

*  ``SpectrumNumBra``

   **Type :** Int (default value: 1)

   **Description :** The number of **left** (bra) excitation operator sets
   onto which a single shifted-BiCG solve is projected (via the Komega
   multiple-vector ``nl`` feature). When this value is :math:`B>1`, each
   ``(eigenstate, ket-operator)`` BiCG solve is reused and projected onto all
   :math:`B` bra sets, so the number of BiCG solves needed for the off-diagonal
   Green's functions drops from :math:`n_{\rm orb}^2` to :math:`n_{\rm orb}`. Bra
   set ``0`` is taken from the ``SingleExcitationBra`` file in the namelist; sets
   ``1`` ... :math:`(B-1)` are read from ``single_ex_bra_1.def`` ...
   ``single_ex_bra_``\ :math:`(B-1)`\ ``.def`` in the run directory. For pair
   excitations, bra set ``0`` is taken from the ``PairExcitationBra`` file and sets
   ``1`` ... :math:`(B-1)` from ``pair_ex_bra_1.def`` ...
   ``pair_ex_bra_``\ :math:`(B-1)`\ ``.def``. All bra sets
   must map to the **same** excited Hilbert sector as the ket. The output for ket
   operator :math:`m`, bra set :math:`b` and eigenstate :math:`n` is written to
   ``**_DynamicalGreen_``\ :math:`n`\ ``_``\ :math:`m`\ ``_``\ :math:`b`\ ``.dat``
   (the operator field is always present in multi-bra mode). This option is only
   effective together with ``SpectrumLoopExct``\ :math:`>0`, and requires the
   shifted-BiCG solver (``CalcType=CG``), ``CalcSpec=Normal``, and either
   ``SingleExcitation`` kets with a namelist ``SingleExcitationBra`` or
   ``PairExcitation`` kets with a namelist ``PairExcitationBra`` (bra set ``0``).
   It composes with ``SpectrumNumOp`` (the full
   ket :math:`\times` bra grid is evaluated in one run). The default :math:`1`
   keeps the single-bra behavior.

*  ``SpectrumBlock``

   **Type :** Int (default value: 0)

   **Description :** When 1, the kets of the operator sets of ``SpectrumNumOp``
   are the right-hand sides of one shifted block BiCG solve for each eigenstate,
   instead of one shifted BiCG solve for each operator set. The same files are written.
   See :ref:`Subsec:modpara_block`. The default :math:`0` keeps the one-by-one solves.

*  ``SpectrumProjectWindow``

   **Type :** Double (default value: 0)

   **Description :** Energy window :math:`\Delta` of the projected
   finite-temperature spectrum. When :math:`\Delta>0`, for each eigenstate
   :math:`n` the components along the computed eigenstates :math:`m` with
   :math:`|E_m-E_n|<\Delta` (including :math:`n` itself) are removed from the ket
   :math:`A|n\rangle` and from the bras :math:`B_b|n\rangle` before the BiCG solve,
   i.e. :math:`\langle n|B_b^{\dagger}Q(z-H)^{-1}QA|n\rangle` with
   :math:`Q=1-\sum_m|m\rangle\langle m|` is computed. The removed terms are written
   to ``**_ProjectedWeight_``\ :math:`n`\ ``_``\ :math:`op`\ ``_``\ :math:`b`\ ``.dat``
   (see :ref:`DynamicalGreen <Subsec:dynamicalG>`), from which the full spectrum
   is recovered as
   :math:`G(z)=G_Q(z)+\sum_m w_m/(z-E_m)`, with :math:`z` including the
   imaginary part of the shift as given there. Since the poles at :math:`z=E_m` within the
   window are removed, the spectrum can be evaluated near :math:`z=E_n`, e.g. at a
   vanishing bosonic Matsubara frequency for susceptibilities, with a tiny imaginary part
   (e.g. ``OmegaMin`` = (0, 1e-8)); an exactly real :math:`z=E_n` is not recommended,
   since the finite accuracy of the eigenvectors leaves tiny components along the
   projected states. All eigenstates in
   the window must have been computed (``exct``); a warning is printed when the
   window of a state reaches the highest computed eigenstate. This option requires
   ``SpectrumLoopExct``\ :math:`>0`, ``SpectrumNumBra``\ :math:`>1`, and
   excitations that keep the Hilbert space (e.g. pair excitations in HubbardGC).
   The default :math:`0` disables the projection.

.. _Subsec:modpara_block:

Shifted block BiCG method (several operators in one solve)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

With ``SpectrumLoopExct`` :math:`>0` and ``SpectrumNumOp`` :math:`=M>1`,
the Green's functions of :math:`M` operator sets are computed for each eigenstate :math:`|n\rangle`,

.. math::

   G_{ba}(z) = \langle n|B_b^{\dagger}\,(z-{\cal H})^{-1} A_a|n\rangle ,
   \qquad a = 0, \ldots, M-1 ,

where the bra operators :math:`B_b` are those of ``SpectrumNumBra`` :math:`>1`, and
:math:`B=A_a` (only the diagonal elements) otherwise.
By default the linear equations :math:`(z-{\cal H})|x_a\rangle = A_a|n\rangle` are solved
one after another with the shifted BiCG method.
When ``SpectrumBlock`` = 1, the :math:`M` kets :math:`A_a|n\rangle` are the right-hand sides of
one solve with the shifted block BiCG method of the :math:`K\omega` library: the solutions for all
the kets and all the frequencies are taken from one block Krylov subspace, which is built with
:math:`M` vectors in each iteration.

Nothing else changes in the input, and the same files
``**_DynamicalGreen_``\ :math:`n`\ ``_``\ :math:`a`\ ``.dat`` (or
``**_DynamicalGreen_``\ :math:`n`\ ``_``\ :math:`a`\ ``_``\ :math:`b`\ ``.dat`` with bra sets)
are written with the same contents (see the stopping criterion below).
What the block solver did is recorded in :ref:`##_SpectrumBlock.dat <Subsec:spectrumblock>`.

**Stopping criterion.** The one-by-one solve stops when the 2-norm of the residual vector is
below :math:`10^{-{\rm LanczosEps}}` at all the frequencies.
The block solve stops when the Frobenius norm of the residual block (the square root of the sum
of the squares of the 2-norms of the residuals of the :math:`M` kets) is not larger than
:math:`10^{-{\rm LanczosEps}}` at all the frequencies; the residual of each ket then satisfies the
criterion of the one-by-one solve. Both are the residuals given by the recurrences.
``Lanczos_max`` is the largest number of iterations of the block solve; one iteration takes
:math:`2M` products with the Hamiltonian (two for each ket, as one iteration of the shifted BiCG
method takes two).

**Kets which cannot be in the block.** The right-hand sides of a block must be linearly
independent. Before the solve the kets are examined in their order:

-  a ket whose norm is below :math:`10^{-15}` has a zero spectrum (as in the one-by-one solves);
-  a ket whose distance to the span of the kets before it is not larger than :math:`10^{-6}` times
   its norm (for example the same operator given twice, or :math:`S^z` at the last site of a state
   with :math:`S^z_{\rm total}=0` after all the other sites) is left out of the block and solved
   alone with the shifted BiCG method;
-  the others form the block. If fewer than two kets are left, no block is formed.

**Fallback.** When the block solve does not end with convergence (the limit ``Lanczos_max`` is
reached, a block becomes linearly dependent in the iteration, a breakdown, or a number which is
not finite), its result is discarded and every ket of the block is solved alone with the shifted
BiCG method. The result, or the error message when these solves do not converge either, is
therefore that of the one-by-one solves. The standard output and ``##_SpectrumBlock.dat`` say
when this happened.

**Cost.** The number of the products with the Hamiltonian is not always smaller than that of the
one-by-one solves. The following numbers were measured for the ground state
with ``LanczosEps`` = 10 and 21 frequencies; "ratio" is the number of products of the block solve
divided by that of the :math:`M` one-by-one solves.

.. csv-table:: Products with the Hamiltonian: block / one by one = ratio
   :header: "Model, operators", ":math:`\eta`", ":math:`M=2`", ":math:`M=3`", ":math:`M=4`", ":math:`M=8`"
   :widths: 34, 6, 15, 15, 15, 15

   "Heisenberg chain, 16 sites, :math:`S^z_{\rm total}=0` (dimension 12870), :math:`S^z_i`", "0.3", "1084 / 1092 = 0.99", "1608 / 1636 = 0.98", "2128 / 2176 = 0.98", "3760 / 4348 = 0.86"
   "", "0.1", "3224 / 3192 = 1.01", "4896 / 4764 = 1.03", "6088 / 6340 = 0.96", "10576 / 12748 = 0.83"
   "Hubbard chain, 8 sites, :math:`U/t=4`, half filling (dimension 4900), :math:`n_{i\uparrow}`", "0.3", "2572 / 2574 = 1.00", "3798 / 3858 = 0.98", "4704 / 5128 = 0.92", "7520 / 10242 = 0.73"
   "", "0.1", "6720 / 6538 = 1.03", "9600 / 9834 = 0.98", "9016 / 13160 = 0.69", "14224 / 26166 = 0.54"
   "Spin chain with a complex Hamiltonian, 10 sites, SpinGC (dimension 1024), :math:`S^+_i`", "0.3", "1016 / 1024 = 0.99", "1398 / 1534 = 0.91", "1816 / 2044 = 0.89", "2768 / 4094 = 0.68"
   "", "0.1", "2928 / 2914 = 1.00", "3834 / 4374 = 0.88", "4192 / 5848 = 0.72", "3744 / 11686 = 0.32"

(:math:`\eta` is ``OmegaIm``; :math:`\omega` runs from :math:`-1` to 7, from :math:`-2` to 14 and from :math:`-1` to 9 for the three models.)
With :math:`\eta = 0.02` the solves of the first two models did not all reach this threshold:
the one-by-one solves stopped with a number which is not finite, and the block solve
converged for some :math:`M` and reached ``Lanczos_max`` = 5000 for others
(the kets are then solved one by one, after the products of the block solve have been spent).

For these models the block solve saves little for a few kets and more for many kets;
it saves the most when the block Krylov subspace
comes close to the whole Hilbert space (small systems, many kets).
This is not the whole cost. Besides the :math:`2M` products, each iteration of the block solve computes
:math:`8M^2 + 4M` inner products of vectors of the Hilbert space inside the library
(the matrices :math:`W^{\dagger}V` and :math:`W^{\dagger}{\cal H}V`, the second orthogonalization against the
two previous blocks, and the orthonormalization of the two new blocks),
:math:`M N_l` inner products for the projections (:math:`N_l` is the number of bra sets when
``SpectrumNumBra`` :math:`>1`, and :math:`M` otherwise), and about :math:`10M^2` vector updates,
whereas the :math:`M` one-by-one solves need a number of these operations which is proportional to :math:`M`
for the same number of products. This work grows as :math:`M^2`, and it is why the elapsed time can be
longer even when the number of products is the same or smaller.
Check the gain for the model at hand with ``##_SpectrumBlock.dat`` before a large calculation.

**Memory.** The block solve keeps seven vectors of the dimension of the Hilbert space for each
operator set (the kets, four blocks of the iteration and two blocks inside the library) and one
for each bra set (when ``SpectrumNumBra`` :math:`>1`), in addition to the vectors of the one-by-one solve, which does not depend on
:math:`M`. It also keeps :math:`N_{\omega}(3M^2 + 2N_lM + N_{\rm out}M)` complex numbers which do not
depend on the dimension (:math:`N_{\omega}` = ``NOmega``, :math:`N_{\rm bra}` = ``SpectrumNumBra``, :math:`N_{\rm out} = \max(N_{\rm bra}, 1)`):
the factorized blocks of each frequency in the library, the projected solutions and the spectra.
The estimate in ``CHECK_Memory.dat`` includes both.

**Restrictions.** ``SpectrumBlock`` = 1 requires ``CalcType`` CG, ``CalcSpec`` = Normal,
``SpectrumLoopExct`` :math:`>0` and ``SpectrumNumOp`` :math:`>1`. It cannot be used with
``SpectrumProjectWindow`` :math:`>0`, with the Sakurai-Sugiura method or with the kernel polynomial
method, and there is no restart of a block solve. The files ``residual.dat``, ``bicg_status.dat``
and ``##_TMComponents.dat`` are written only by the one-by-one solves.
The dimension of the Hilbert space per process must be at most :math:`2^{31} - 2`.

.. _Subsec:modpara_ss:

Sakurai-Sugiura method (eigenvalues inside a circle)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

When ``SSNumQuad`` :math:`>0`, the dynamical Green's function is computed
at the points

.. math::

   z_j = {\rm Re}\,{\tt OmegaOrg} + {\tt SSCenter} + {\tt SSRadius}\, e^{i \theta_j},
   \qquad \theta_j = \frac{2\pi (j - 1/2)}{\tt SSNumQuad}
   \quad (j = 1, \cdots, {\tt SSNumQuad})

on a circle of the complex frequency plane instead of the grid of
``OmegaMin``, ``OmegaMax`` and ``NOmega`` (these three, ``OmegaIm`` and the imaginary
part of ``OmegaOrg`` are not used), and the Sakurai-Sugiura method extracts its poles and residues
inside the circle from these values:

.. math::

   G(z) = \langle \Phi | \hat{B}^\dagger (z - \hat{\cal H})^{-1} \hat{A} | \Phi \rangle
   = \sum_n \frac{\langle \Phi | \hat{B}^\dagger | n \rangle \langle n | \hat{A} | \Phi \rangle}{z - E_n} .

The poles are the eigenvalues :math:`E_n` of the Hamiltonian (in the sector reached by the
excitation operator) to which the excited state has a non-zero weight,
and the residues are these weights.
In other words, the positions and the weights of the delta functions of the spectrum
are obtained without a broadening.
They are written to :ref:`##_SSEigen.dat <Subsec:sseigen>`;
``##_DynamicalGreen.dat`` holds the Green's function at the points :math:`z_j` as usual.
The eigenvectors are not computed.

This mode is available with ``CalcType`` CG (the shifted BiCG method; all the points are
obtained from one Krylov subspace) and FullDiag, for a single spectrum
(not with ``SpectrumLoopExct``, ``SpectrumNumOp`` :math:`>1` or ``SpectrumNumBra`` :math:`>1`).
The convergence threshold of the BiCG method (``LanczosEps``) should be tight (e.g. 14),
because the result cannot be more accurate than the Green's function.

.. warning::

   The number of the eigenvalues with a weight inside the circle should be small
   (up to about six). For more, the accuracy is lost quickly and without an error message,
   because the method works with powers of the frequency.
   For example, for :math:`\hat{A} = \hat{S}^z_0` in the 8-site Heisenberg chain
   the errors of the eigenvalues were :math:`5 \times 10^{-11}` with four of them inside,
   :math:`3 \times 10^{-10}` with six, and :math:`5 \times 10^{-3}` with eight.
   To check a result, repeat the calculation with a smaller or a shifted circle
   around the eigenvalues of interest and compare.
   With ``CalcSpec`` 2 (recalculation from the saved coefficients) this needs no
   matrix-vector product.

*  ``SSNumQuad``

   **Type :** Int (default value: 0)

   **Description :** The number of the quadrature points on the circle
   (:math:`\ge 2`; typically 32-128). The default 0 disables this mode.
   The points share the matrix-vector products of the BiCG method.

*  ``SSCenter``

   **Type :** Complex (default value: 0)

   **Description :** The center of the circle, as a frequency measured from
   the real part of ``OmegaOrg`` (like ``OmegaMin`` and ``OmegaMax``).
   Specify the real and imaginary parts in that order separated by a
   space; the imaginary part can be omitted.

*  ``SSRadius``

   **Type :** Double (positive; no default value)

   **Description :** The radius of the circle. The circle must not pass close
   to an eigenvalue.

*  ``SSNumMoment``

   **Type :** Int (default value: ``SSNumQuad``/4)

   **Description :** The number of the moments, i.e. the largest number of poles
   the method has room for (:math:`1 \le` ``SSNumMoment`` :math:`\le` ``SSNumQuad``/2).
   The eigenvalues just outside the circle also use this room.
   The numerical rank which was actually used is printed and written to the output file:
   when it reaches ``SSNumMoment``, a warning is printed and the result must not be trusted
   (increase ``SSNumMoment`` and ``SSNumQuad``, or use a smaller circle).

*  ``SSTol``

   **Type :** Double (default value: 1e-12)

   **Description :** The relative cut-off of the singular values of the Hankel matrix
   of the method (:math:`0 \le` ``SSTol`` :math:`< 1`).

.. _Subsec:modpara_kpm:

Kernel polynomial method (spectrum from Chebyshev moments)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

When ``KPMNumMoment`` :math:`>0`, the dynamical Green's function on the frequency grid of
``OmegaMin``, ``OmegaMax`` and ``NOmega`` is computed by the kernel polynomial method (KPM)
instead of the shifted BiCG method. The Chebyshev moments

.. math::

   \mu_n = \langle \Phi | \hat{B}^\dagger\, T_n(\tilde{\cal H})\, \hat{A} | \Phi \rangle
   \quad (n = 0, \cdots, N-1), \qquad
   \tilde{\cal H} = \frac{\hat{\cal H} - b}{a}, \quad
   a = \frac{({\tt KPMEmax} - {\tt KPMEmin})(1 + {\tt KPMMargin})}{2}, \quad
   b = \frac{{\tt KPMEmax} + {\tt KPMEmin}}{2}

(:math:`T_n`: Chebyshev polynomial, :math:`N` = ``KPMNumMoment``) are computed with the recursion
:math:`T_{n+1}(x) = 2 x T_n(x) - T_{n-1}(x)`, and the Green's function is the series

.. math::

   G(z) = \langle \Phi | \hat{B}^\dagger (z - \hat{\cal H})^{-1} \hat{A} | \Phi \rangle
   \simeq \frac{1}{a s} \sum_{n=0}^{N-1} (2 - \delta_{n0})\, g_n\, \mu_n\, (\zeta - s)^n ,
   \qquad \zeta = \frac{z - b}{a}, \quad s = \sqrt{\zeta - 1}\sqrt{\zeta + 1}

at :math:`z = \omega +` ``OmegaOrg`` (the same :math:`z` as in the BiCG method, with the imaginary
part ``OmegaIm``), where :math:`g_n` are the damping factors of the kernel ``KPMKernel``.
The result is written to ``##_DynamicalGreen.dat`` in the usual format, and the moments to
:ref:`##_KPMMoments.dat <Subsec:kpmmoments>`.

**Cost.** One matrix-vector product gives two moments when there is no bra operator
(:math:`N/2` products for an even :math:`N`, :math:`(N+1)/2` for an odd one), and one moment
when bra operators are given (:math:`N-1` products). The number of the products is printed. The number of the products is fixed in advance: there is no
convergence criterion and no breakdown, and all the frequencies share the products.
Three vectors are used besides the excited state(s), also during the
automatic estimate of the spectral bounds.

**Resolution, and the meaning of** ``OmegaIm``. The series is a polynomial of degree :math:`N-1`
in the energy, so that structures finer than about :math:`\pi a / N` cannot be represented.

*  ``KPMKernel`` 1 (Jackson, the default): each delta function of the spectrum becomes a nearly
   Gaussian peak of the width :math:`\sigma \simeq \pi a / N` at the center of the interval
   (narrower towards its ends), **in addition to** the Lorentzian width ``OmegaIm``.
   For a diagonal retarded response (:math:`B=A`), the Jackson kernel suppresses Gibbs
   oscillations and preserves the nonnegativity of :math:`-\mathrm{Im}\,G/\pi`.
   Off-diagonal responses can have either sign. Choose :math:`N` from the resolution needed, and ``OmegaIm`` smaller
   than :math:`\pi a / N` (it may be 0) unless a Lorentzian width is wanted.
*  ``KPMKernel`` 0 (no kernel): the truncated series. With ``OmegaIm`` :math:`= \eta > 0` it
   converges to the exact Green's function, i.e. to the result of the BiCG method,
   with an error which decreases like :math:`e^{-N \eta / a}`
   (:math:`N \simeq 25\, a / \eta` for an error of :math:`10^{-10}` relative to the peak height).
   With fewer moments it shows oscillations (Gibbs phenomenon), and with ``OmegaIm`` 0
   it does not converge inside the interval (HPhi prints a warning).
*  ``KPMKernel`` 2 (Lorentz): a nearly Lorentzian broadening of the width
   :math:`\lambda a / N` (:math:`\lambda` = ``KPMLambda``), in addition to ``OmegaIm``.

**Spectral bounds.** All the eigenvalues of the Hamiltonian in the sector of the excited state
must lie in the interval [``KPMEmin``, ``KPMEmax``] (energies, not frequencies measured from ``OmegaOrg``).
This holds also for the eigenvalues to which the excited state has no weight, because rounding
errors bring them in, and the Chebyshev polynomials grow exponentially outside the interval.
When the two keywords are absent, HPhi estimates the smallest and the largest eigenvalue
by the Lanczos method started from a random vector (at most 300 products; it stops when
both values have moved by less than :math:`10^{-3}` of their distance during ten steps)
and widens the interval by 5 % of its width on each side. The interval used is printed and
written to ``##_KPMMoments.dat``. The estimate is not a proof:

*  if the vectors of the recursion grow, which is what an eigenvalue outside the interval causes,
   HPhi stops with an error message and writes neither the spectrum nor the moments.
   Give then a wider interval by hand;
*  this test catches a divergence. An eigenvalue slightly outside the interval can spoil the
   highest moments before the test reacts. If in doubt, repeat with a wider interval
   (the spectrum must not change beyond the change of the resolution).

A wider interval costs resolution (:math:`\propto a / N`), nothing else.
The random vector depends on the number of the processes, so that the automatic interval
and, within the resolution, the spectrum do as well: give ``KPMEmin`` and ``KPMEmax``
for results which are reproducible to rounding errors.

**What is supported.** ``CalcType`` CG only; a single spectrum with ``SingleExcitation`` or
``PairExcitation``, optionally with bra operators (``SingleExcitationBra`` / ``PairExcitationBra``);
``CalcSpec`` 1 (the moments are computed and saved) and 2 (the spectrum is recomputed from the
saved moments without matrix-vector products: another frequency grid, ``OmegaIm``, kernel, or a
smaller ``KPMNumMoment``; the interval, ``KPMMargin`` and the bra/ket operators are those of the saved run:
``KPMEmin``, ``KPMEmax`` and ``KPMMargin`` of ModPara are not used, and a note is printed when they differ;
they must nevertheless be valid if they are present).
The file is validated as a whole (see :ref:`##_KPMMoments.dat <Subsec:kpmmoments>`).
When the excited state vanishes, the spectrum is zero and moments which are all zero are saved.
Not supported, and rejected with an error message: ``SpectrumLoopExct``,
``SpectrumNumOp`` :math:`>1`, ``SpectrumNumBra`` :math:`>1`, the Sakurai-Sugiura mode,
``CalcSpec`` 3-5 (a calculation of the moments cannot be continued), and ``CalcSpec`` 2
together with bra operators in the namelist. To recompute a spectrum which was saved with bra operators
(an off-diagonal Green's function), remove ``SingleExcitationBra`` / ``PairExcitationBra`` from the
namelist of the ``CalcSpec`` 2 run: the saved moments already are those of the bra and the ket.

*  ``KPMNumMoment``

   **Type :** Int (default value: 0)

   **Description :** The number :math:`N` of the Chebyshev moments (:math:`\ge 2`).
   The default 0 disables this mode.

*  ``KPMKernel``

   **Type :** Int (default value: 1)

   **Description :** The kernel: 0 none, 1 Jackson, 2 Lorentz.

*  ``KPMLambda``

   **Type :** Double (default value: 4.0)

   **Description :** The parameter :math:`\lambda > 0` of the Lorentz kernel,
   :math:`g_n = \sinh[\lambda (1 - n/N)] / \sinh \lambda`. It is used only with ``KPMKernel`` 2.

*  ``KPMEmin``, ``KPMEmax``

   **Type :** Double (no default value: estimated by the Lanczos method)

   **Description :** A lower and an upper bound of the eigenvalues of the Hamiltonian in the
   sector of the excited state. They must be given together, and the half-width :math:`a`
   above and its inverse must be finite. With ``CalcSpec`` 2 they are not
   used (those of the saved moments are taken).

*  ``KPMMargin``

   **Type :** Double (default value: 0.01)

   **Description :** The interval is scaled to
   :math:`[-1/(1 + {\tt KPMMargin}), 1/(1 + {\tt KPMMargin})]` instead of :math:`[-1, 1]`
   (:math:`\ge 0`), which keeps eigenvalues at the bounds away from the ends, where the
   expansion is singular. With ``CalcSpec`` 2 it is not used (that of the saved moments is taken).

Real time evolution method
~~~~~~~~~~~~~~~~~~~~~~~~~~

*  ``Lanczos_max``

   **Type :** Int (positive integer)

   **Description :** The total number of real time evolution steps is
   specified with this parameter. This remains an absolute total step
   count during v3 restart. A value at or below the saved next step is a
   valid no-op after the time-grid boundary has been validated.

*  ``ExpandCoef``

   **Type :** Int (positive integer)

   **Description :** A required positive integer less than ``INT_MAX`` giving
   the expansion order :math:`n` for the real-time evolution method;

   Older raw expert-mode TE inputs that omitted this parameter silently used
   first-order Taylor propagation. Such inputs now fail validation; set
   ``ExpandCoef=1`` explicitly to retain that order, or select a higher order
   after checking convergence. Standard-mode inputs are unaffected because
   StdFace always writes this parameter.

   .. math:: \exp\left(-i \mathcal{H} \Delta t \right) = \sum_{i=0}^{N}\frac{1}{n!}\left(-i \mathcal{H} \Delta t \right)^n.



*  ``ExpecInterval``

   **Type :** Int (positive integer)

   | **Description :** An integer giving the interval steps of
     calculating the correlation functions.
   | **Note:** A small interval increases the time cost of calculations.

*  ``OutputInterval``

   **Type :** Int (positive integer)

   | **Description :** An integer giving the interval steps of output
     the wave function.
   | The wave vector is output when ``OutputEigenVec=1`` in ``CalcMod``
     file, and the v3 TimeEvolution continuation checkpoint is written when
     ``ReStart=1`` or 2. A positive ``OutputInterval`` is required in either
     case. The time table must contain the saved next step. Explicit interval
     and iteration-count values must be finite integers less than ``INT_MAX``.

.. _Subsec:modpara_tekrylov:

*  ``TEKrylovDim``

   **Type :** Int (0 or an integer :math:`\ge 2`, default value: 0)

   **Description :** When ``TEKrylovDim`` :math:`>0`, the propagator
   :math:`\exp(-i {\cal H} \Delta t)` of each time step is applied by the Krylov subspace
   method (:ref:`Sec:realtime_krylov`) instead of by the Taylor expansion, and ``TEKrylovDim``
   is the largest dimension :math:`m` of the Krylov subspace (20 - 40 is a usual choice).
   The method keeps :math:`m` vectors of the dimension of the Hilbert space in addition to
   those of the Taylor expansion (16 :math:`m` bytes times the dimension; they are included in
   the estimate of ``CHECK_Memory.dat``, and their size is printed at the start of the calculation). A larger subspace allows a longer part of the time step
   to be done at once, a smaller one makes the method divide the time step into more sub-steps;
   the accuracy is set by ``TEKrylovTol`` in both cases.
   With ``TEKrylovDim`` :math:`>0`, ``ExpandCoef`` is not used (it must still be a valid value),
   and the file ``TEKrylov.dat`` (:ref:`Subsec:tekrylov`) is written.
   The Hamiltonian of each step, the times, the output and the restart are those of the Taylor
   expansion; a calculation started with one of the two methods can be continued with the other.
   The dimension of the Hilbert space per process must be at most :math:`2^{31} - 2`.
   This keyword is only for the real-time evolution.

*  ``TEKrylovTol``

   **Type :** Double (positive, default value: 1e-12)

   **Description :** The tolerance for the estimated error of the state after **one** time
   step, relative to its norm (the 2-norm of the difference from the exact
   :math:`\exp(-i {\cal H} \Delta t)|\Phi\rangle`). The errors of the steps add up: after
   :math:`N` steps the error is about :math:`N` times that of one step at most
   (:ref:`Sec:realtime_krylov`). Rounding errors are not included in the estimate.
   The default costs a few more products with the Hamiltonian per step than ``1e-9``
   (2 and 4 more in the two cases of the table in :ref:`Sec:realtime_krylov`).
   Can be given only with ``TEKrylovDim`` :math:`>0`.

*  ``TEKrylovMaxIter``

   **Type :** Int (positive integer, default value: 100 :math:`\times` ``TEKrylovDim``)

   **Description :** The largest number of products with the Hamiltonian in one time step.
   When a time step is not completed within this number, or when no part of it can be done
   within ``TEKrylovTol`` in ``TEKrylovDim`` dimensions, the calculation stops with a message
   (on all the processes): reduce the time step, or increase ``TEKrylovDim``,
   ``TEKrylovMaxIter`` or ``TEKrylovTol``.
   Can be given only with ``TEKrylovDim`` :math:`>0`.


HubbardGC and SpinlessFermionGC with TransSym
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Omit ``2Sz``, ``Nup``, ``Ndown`` and ``Ncond``; explicit values, including
zero, are rejected. ``ParticleParity`` optionally restricts the sector to even
or odd particle numbers. See :ref:`Subsec:TransSym` for the dimensions, pair
terms and file identity.

SpinGC with TransSym
~~~~~~~~~~~~~~~~~~~~

For a spin-one-half SpinGC sector (``CalcModel=4``), omit ``2Sz``, ``Nup``,
``Ndown`` and ``Ncond``. Explicit values, including zero, are rejected rather
than ignored. The allowed site count is
``0 < Nsite < CHAR_BIT * sizeof(unsigned long)``.
``Lanczos_max``, ``initial_iv`` and CG convergence parameters retain their
usual meaning. TPQ/cTPQ parameters describe samples within one symmetry
sector; ``InvTemp`` cannot request eigenvector output in sector cTPQ.
TE uses positive ``ExpandCoef``, a finite nondecreasing time grid, and
``ExpecInterval``/``OutputInterval`` for observables/checkpoints. See
:ref:`Subsec:TransSym` for magnetization moments, import semantics and examples.
``SpinFlipParity`` adds the global spin flip to the sector, also for ``Spin``
with ``2Sz=0`` (:ref:`Subsec:TransSymSpinFlip`).

.. raw:: latex

   \newpage
