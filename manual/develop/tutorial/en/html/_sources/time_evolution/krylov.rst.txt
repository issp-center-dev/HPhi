Time evolution by the Krylov subspace method
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

In the previous tutorials each time step :math:`|\Phi(t + \Delta t)\rangle = e^{-i H \Delta t} |\Phi(t)\rangle`
was computed with the Taylor expansion of the exponential up to the order ``ExpandCoef`` (10 in the standard mode).
The order is fixed, so that the error depends on the time step, and it is the user who has to check it.
With the Krylov subspace method the exponential is computed in the subspace spanned by
:math:`|\Phi\rangle, H|\Phi\rangle, H^2|\Phi\rangle, \cdots`, and the number of the products with the Hamiltonian
is chosen in each step from an estimate of the error: the accuracy is given (``TEKrylovTol``) instead of the order.

Here we repeat the :doc:`U quench of the Hubbard model <Uquench>` with a time step 20 times longer,
:math:`\Delta t = 0.2`, with both methods. The files are in ``samples/tutorial_3.3``, and ``run.sh`` there
does all the steps below (``sh run.sh /path/to/HPhi``).

Ground state and input files
""""""""""""""""""""""""""""

``stan1.in`` is that of the :doc:`U quench <Uquench>`. In ``stan2.in`` only the last two lines differ::

 dt = 0.2
 lanczos_max = 51

(50 time steps up to :math:`t = 10`; the first of the 51 rows of the output is the initial state).
The ground state is computed, and the input files of the time evolution are written by the standard mode
without running it (``-sdry``). The parameters of the Krylov subspace method are keywords of the expert mode
(the ``ModPara`` file). ::

 HPhi -s stan1.in
 HPhi -sdry stan2.in

Taylor expansion
""""""""""""""""

First run the time evolution as it is, with the Taylor expansion, and keep the results. ::

 HPhi -e namelist.def
 cp output/Norm.dat output/Norm_taylor.dat
 cp output/SS.dat output/SS_taylor.dat

The log shows ``Start: TimeEvolution by Taylor Expansion``.

Krylov subspace method
""""""""""""""""""""""

Add two lines to ``modpara.def`` ::

 TEKrylovDim    20
 TEKrylovTol    1e-12

and run again. ``TEKrylovDim`` is the largest dimension of the Krylov subspace (the method keeps this number of
vectors in memory; ``0``, the default, selects the Taylor expansion), and ``TEKrylovTol`` is the tolerance for the
estimated error of one time step (``1e-12`` is the default). ``ExpandCoef`` is not used. ::

 HPhi -e namelist.def
 cp output/Norm.dat output/Norm_krylov.dat
 cp output/SS.dat output/SS_krylov.dat
 cp output/TEKrylov.dat output/TEKrylov_dt0.2.dat

The log shows ``Start: TimeEvolution by Krylov Subspace Method``, and at the end ::

 Krylov subspace method: 50 time steps, 550 products with the Hamiltonian (11.00 per step), 50 sub-steps, largest error estimate of a step 1.060e-13.

The cost of each step is in ``output/TEKrylov.dat`` (time, products with the Hamiltonian, sub-steps,
error estimate, step)::

  # time, products, sub-steps, error estimate, step_i
 0.0000000000000000 0 0 0.000000e+00 0
 0.2000000000000000 11 1 1.059747e-13 1
 0.4000000000000000 11 1 1.059700e-13 2
 ...

Norm, energy and double occupancy
"""""""""""""""""""""""""""""""""

The norm before the normalization of each step (``Norm.dat``) and the energy after the quench (``SS.dat``) are conserved
by the exact evolution::

 gnuplot> plot "output/Norm_taylor.dat" u 1:2 w lp, "output/Norm_krylov.dat" u 1:2 w lp
 gnuplot> plot [0.1:] "output/SS_taylor.dat" u 1:2 w lp, "output/SS_krylov.dat" u 1:2 w lp

With the Taylor expansion of the order 10 the norm deviates from one by up to :math:`3 \times 10^{-4}` and the energy changes by
:math:`0.09`: this time step is too long for this order. With the Krylov subspace method the deviation of the norm
is :math:`4 \times 10^{-16}` and the energy changes by :math:`2 \times 10^{-13}`, with 11 products per step instead of 10.

Note that the norm is a check for the Taylor expansion only. The approximation of the Krylov subspace method is unitary,
so that its ``Norm.dat`` stays one to the rounding error whatever ``TEKrylovTol`` is: it does **not** indicate the accuracy.
The accuracy is that asked for by ``TEKrylovTol`` (the estimates are in the fourth column of ``TEKrylov.dat``); to check it,
repeat the calculation with a tighter tolerance, or compare with another time step as below.
The double occupancy (the fourth column of ``SS.dat``) at :math:`t = 10` is

.. csv-table::
   :header: "method", ":math:`\Delta t`", "products per step", "products in total", ":math:`D(t = 10)`"

   "Taylor expansion, order 10", "0.05", "10", "2000", "1.2354753439"
   "Taylor expansion, order 10", "0.2", "10", "500", "1.2294585399"
   "Krylov subspace method", "0.2", "11", "550", "1.2354753251"
   "Krylov subspace method", "0.5", "17", "340", "1.2354753251"

The first line is the Taylor expansion with a shorter time step (``stan4.in``: ``dt = 0.05``, ``lanczos_max = 201``;
``HPhi -s stan4.in``), which ``run.sh`` runs last as a reference: it agrees with the Krylov subspace method to
:math:`2 \times 10^{-8}`. (With ``dt = 0.01`` and ``lanczos_max = 1001``, which is not part of ``run.sh`` and
takes 10000 products, the Taylor expansion gives 1.2354753251. The :doc:`previous tutorial <Uquench>` itself ends at
:math:`t = 9.99`.)

A longer time step
""""""""""""""""""

``stan3.in`` has :math:`\Delta t = 0.5` (``lanczos_max = 21``). Write the input files again, add the two lines
to ``modpara.def`` and run::

 HPhi -sdry stan3.in
 (add TEKrylovDim and TEKrylovTol to modpara.def)
 HPhi -e namelist.def
 cp output/SS.dat output/SS_krylov_dt0.5.dat
 cp output/TEKrylov.dat output/TEKrylov_dt0.5.dat

Each time step now takes 17 products, and the whole evolution 340; the results at the common times are the same
(last line of the table). With the Taylor expansion of the order 10 this time step gives a norm of the order of :math:`10^{3}`.
The time step of the Krylov subspace method is thus chosen from the times at which the results are needed
(and, for a time-dependent Hamiltonian, from the time dependence), not from the accuracy of the exponential.

Remarks
"""""""

*  ``TEKrylovTol`` is the tolerance of **one** time step; the errors of the steps add up. Check the result with
   another tolerance when the accuracy matters (the norm does not show the error, see above).
*  ``TEKrylov.dat`` belongs to one run: a new time evolution with the Taylor expansion in the same directory removes it
   (this is why it is copied above).
*  When a time step is too long for ``TEKrylovDim`` dimensions, it is divided into sub-steps automatically
   (the third column of ``TEKrylov.dat``). A calculation whose time step cannot be completed within
   ``TEKrylovMaxIter`` products (default: 100 times ``TEKrylovDim``) stops with a message.
*  The method needs ``TEKrylovDim`` additional vectors of the dimension of the Hilbert space. For a system at the limit
   of the memory, use the Taylor expansion with a smaller time step.
*  For a time-dependent Hamiltonian (laser pulse) the Hamiltonian is taken as constant during each time step, as
   with the Taylor expansion, and the results of the two methods agree at the same time step. The error of this
   approximation is proportional to the time step and is not reduced by the Krylov subspace method:
   the time step must still resolve the time dependence.
*  All the other features of the time evolution (output, restart, pump types) are unchanged.
   See the section of the ``ModPara`` file in the manual for the keywords, and the section of the real time evolution
   in the chapter of the algorithms for the method and its cost.
