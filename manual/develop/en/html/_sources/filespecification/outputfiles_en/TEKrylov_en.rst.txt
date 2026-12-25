.. highlight:: none

.. _Subsec:tekrylov:

TEKrylov.dat
------------

| (For the real time evolution method with ``TEKrylovDim`` :math:`>0` in the
  :ref:`ModPara <Subsec:modpara_tekrylov>` file) This file shows what each time step
  of the Krylov subspace method (:ref:`Sec:realtime_krylov`) cost: the number of
  products with the Hamiltonian, the number of sub-steps into which the time step was
  divided, and the estimate of the error of the step. The rows are those of
  ``Norm.dat``; a row of a step which does not propagate the state (the first row of
  a time table) has zeros. The file belongs to one trajectory: a new (not restarted) time
  evolution starts it anew, and a new time evolution with the Taylor expansion removes the
  file of an earlier run. On a restart the rows before the restart step are kept and the
  later ones are dropped, like in ``Norm.dat``, also when the restart uses the Taylor expansion.
  Steps computed with the Taylor expansion have no row: when the earlier part was computed
  with the Taylor expansion, the file starts at the first step of the continuation, and after a
  restart with the Taylor expansion it ends before the restart step. If the steps of the
  kept rows do not increase, the rows cannot be those of the continued run: the file is then
  started anew with a warning (removed without a warning when the restart uses the Taylor expansion).
  A time evolution with the Taylor expansion does not use the file: if it cannot remove or
  update the file of an earlier run, it prints a warning and goes on.
  Use regular files for this output and its temporary file (``.part``).
  If either path needed by the solver is a directory, a symbolic link or a named pipe,
  Taylor propagation leaves it alone and Krylov propagation stops with an error.
  An example of the file is as follows.

::

     # time, products, sub-steps, error estimate, step_i
    0.0000000000000000 0 0 0.000000e+00 0
    0.2000000000000000 11 1 1.059747e-13 1
    0.4000000000000000 11 1 1.059700e-13 2
    0.6000000000000000 11 1 1.059666e-13 3
    0.8000000000000000 11 1 1.059636e-13 4

File name
~~~~~~~~~

*  TEKrylov.dat

File format
~~~~~~~~~~~

*  Line 1: Header

*  Lines 2-: [double01] [int01] [int02] [double02] [int03].

Parameters
~~~~~~~~~~

*  [double01]

   **Type :** Double

   **Description :** Time :math:`t` (that of ``Norm.dat``).

*  [int01]

   **Type :** Int

   **Description :** The number of products with the Hamiltonian used for this time step
   (the product for the energy, which is computed after each step with both methods,
   is not counted).

*  [int02]

   **Type :** Int

   **Description :** The number of sub-steps into which the time step was divided.

*  [double02]

   **Type :** Double

   **Description :** The sum of the error estimates of the sub-steps, relative to the norm
   of the state. It is at most ``TEKrylovTol``.

*  [int03]

   **Type :** Int

   **Description :** Time step.

.. raw:: latex

   \newpage
