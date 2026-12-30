.. highlight:: none

TMComponents.dat
----------------

This text file stores the coefficients used by Lanczos or BiCG for
restart and recalculation. The format depends on the solver.

File name
~~~~~~~~~

*  ``##_TMComponents.dat``

``##`` is ``CDataFileHead`` in the ModPara file.

Lanczos file format
~~~~~~~~~~~~~~~~~~~

*  Line 1: ``step``
*  Line 2: ``dnorm``
*  The next ``step`` lines: ``alpha beta``
*  Ground-state restart only, final line:
   ``# nproc P nthreads T``

``alpha`` and ``beta`` are the Lanczos tridiagonal components
:math:`\alpha_i` and :math:`\beta_i`. The final comment records the MPI
process and OpenMP thread counts used to write the corresponding
``recalcvec`` files. A ground-state restart rejects a different process
or thread count. Older files without this comment are accepted with a
warning and therefore must be restarted with the same environment.

BiCG spectrum coefficients
~~~~~~~~~~~~~~~~~~~~~~~~~~

For BiCG spectra (``CalcType=3``), line 1 gives the number of saved steps.
Line 2 holds the real and imaginary parts of the seed frequency. Each
step then stores three complex numbers as real/imaginary pairs:
``alpha``, ``beta`` and the residual projected onto the bra.
With ``CalcSpec=2``, HPhi evaluates the saved Krylov projection on the
requested frequency grid. A singular projected system at a requested
frequency causes the calculation to fail.

The file is written by ``CalcSpec`` = 1, 3 and 5 (when the calculation
converges or stops at ``Lanczos_max``; not with several bra operator sets,
``SpectrumNumBra`` > 1, and not by the block solver, ``SpectrumBlock`` = 1,
unless it falls back to solving the kets one by one) and read by 2, 4 and 5;
mode 4 does not change it. In modes 4 and 5 the number of saved steps must be
the same as
that stored in the ``recalcvec`` files of all processes, otherwise the
calculation stops with an error. The excited state is not stored here or in
``recalcvec``: modes 4 and 5 rebuild it from the eigenvector and the
excitation operators of the original run. See ``CalcSpec`` in
:ref:`the CalcMod file <Subsec:calcmod>`.

The reader accepts older files with ten fractional digits on line 2.
If this rounding changed the seed, regenerate the coefficients with the
current writer to recover the precision of the original calculation.
Spectrum files have no environment comment.

.. raw:: latex

   \newpage
