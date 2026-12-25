.. highlight:: none

.. _Subsec:spectrumblock:

SpectrumBlock.dat
-----------------

| (For the calculation of dynamical Green's functions with ``SpectrumBlock`` = 1 in the
  :ref:`ModPara <Subsec:modpara_block>` file) This file records, for each eigenstate of
  ``SpectrumLoopExct``, how the operator sets were treated by the shifted block BiCG method:
  how many kets formed the block, how many were solved alone, the number of iterations and of
  products with the Hamiltonian, and the residual. The line of an eigenstate is written also when
  a solve of a single ket failed after it (the run then stops; [int04] counts the solves which were started,
  so that [int03], [int04] and [int05] do not add up to [int02]). A run with ``SpectrumBlock`` = 1 writes the
  file anew; the file is not read by HPhi, and a run without the keyword neither writes nor
  removes it. An example of the file is as follows.

::

    # Shifted block BiCG (SpectrumBlock = 1), one line for each eigenstate.
    # threshold (Frobenius norm of the residual block) = 9.99999999999999980e-13
    # idx  n_op  n_block  n_single  n_zero  iteration  status  products_block  products_single  residual_block
        0     4     4     0     0       331      0           2648              0     9.172515047925972e-13

File name
~~~~~~~~~

*  ##_SpectrumBlock.dat

## indicates [string02] in a ModPara file.

File format
~~~~~~~~~~~

*  Lines 1-3: Header (line 2: the threshold :math:`10^{-{\rm LanczosEps}}`, with which the Frobenius norm of the residual block is compared)

*  Lines 4-: [int01] [int02] [int03] [int04] [int05] [int06] [int07] [int08] [int09] [double01].

Parameters
~~~~~~~~~~

*  [int01]

   **Type :** Int

   **Description :** The index :math:`n` of the eigenstate.

*  [int02]

   **Type :** Int

   **Description :** The number of operator sets (``SpectrumNumOp``). It is the sum of
   [int03], [int04] and [int05] when the eigenstate was completed.

*  [int03]

   **Type :** Int

   **Description :** The number of kets whose spectra come from the block solve.
   It is 0 when no block was formed or when the block solve was given up.

*  [int04]

   **Type :** Int

   **Description :** The number of kets solved alone with the shifted BiCG method:
   those left out of the block because they depend linearly on the kets before them,
   the only independent ket when no block was formed ([int07] = :math:`-1`), and,
   after a fallback, those of the block.

*  [int05]

   **Type :** Int

   **Description :** The number of kets of zero norm (their spectra are zero).

*  [int06]

   **Type :** Int

   **Description :** The number of iterations of the block solve.

*  [int07]

   **Type :** Int

   **Description :** How the block solve ended: 0 converged, :math:`-1` no block was formed,
   1 ``Lanczos_max`` was reached, 2 the solution did not exist at a step for a frequency,
   4 breakdown, 5 a number which is not finite appeared, 6 a block became linearly dependent,
   7 the solver could not be initialized. With a value other than 0 and :math:`-1` the kets
   of the block were solved alone (fallback).

*  [int08]

   **Type :** Int

   **Description :** The number of products with the Hamiltonian in the block solve
   (:math:`2 \times` the number of kets in the block :math:`\times` [int06]), also when it was given up.

*  [int09]

   **Type :** Int

   **Description :** The number of products with the Hamiltonian in the solves of [int04].

*  [double01]

   **Type :** Double

   **Description :** The largest Frobenius norm of the residual block over the frequencies after
   the last iteration, as given by the recurrences. It is at most the threshold when the block
   solve converged, 0 when no block was formed and ``nan`` after a fallback.

.. raw:: latex

   \newpage
