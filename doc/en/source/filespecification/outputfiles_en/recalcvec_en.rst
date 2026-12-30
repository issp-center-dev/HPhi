.. highlight:: none

recalcvec.dat
-------------

This per-rank binary file stores the vectors required to continue a
ground-state Lanczos calculation or a shifted-BiCG spectrum calculation.

File name
~~~~~~~~~

*  ``##_recalcvec_rank_$$.dat``

``##`` is ``CDataFileHead`` in the ModPara file, and ``$$`` is the MPI
rank.

File format
~~~~~~~~~~~

Ground-state Lanczos writes:

::

    unsigned long step;
    unsigned long local_size;
    complex double v0[local_size + 1];
    complex double v1[local_size + 1];

The two header fields are written separately, followed by the two
Lanczos vectors. Index zero of each vector is unused.

Shifted BiCG writes a different legacy payload:

::

    int step_or_status;
    unsigned long local_size;
    complex double residual[local_size + 1];
    complex double old_residual[local_size + 1];
    complex double shadow_residual[local_size + 1];
    complex double old_shadow_residual[local_size + 1];

The binary representation is platform-dependent. A restart must use
the same MPI process count and local dimensions as the run that wrote
the files.

For a BiCG spectrum the files are written by ``CalcSpec`` = 3 and 5 (when the
calculation converges or stops at ``Lanczos_max``) and read by 4 and 5; mode
4 does not change them. ``step_or_status`` is the iteration count as the solver
returned it: its sign is negative both for a converged calculation and for one
stopped at ``Lanczos_max``, and only the absolute value, the number of saved
iterations, is used. This absolute value must be the
same on all processes and equal to the number of steps in
``##_TMComponents.dat``; a missing file on some processes, another
``local_size`` or a truncated file is an error. The excited state (the right
hand side and the bra of the projection) is not among the saved vectors:
modes 4 and 5 rebuild it from the eigenvector and the excitation operators of
the original run. See ``CalcSpec`` in :ref:`the CalcMod file <Subsec:calcmod>`.

.. raw:: latex

   \newpage
