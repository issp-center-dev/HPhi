.. highlight:: none

Real time evolution method
==========================

In :math:`{\mathcal H}\Phi`, real time evolution calculation is done by using the following relation

.. math::

 |\Phi (t_n)\rangle = \exp (-i {\cal H}  \Delta t_n)|\Phi (t_{n-1})\rangle,

where :math:`|\Phi(t_0)\rangle` is an initial wave function and :math:`t_n = \sum_{j=1}^n  \Delta t_j`.
In calculation, we approximate :math:`\exp (-i {\cal H}  \Delta t_n)` as

.. math::

 \exp (-i {\cal H}  \Delta t_n) =\sum_{l=0}^m \frac{1}{l!}(-i {\cal H}  \Delta t_n)^l .

Here, the cut-off integer :math:`m` is set by ``ExpandCoef`` in ``ModPara``.
Each step is normalized; ``Norm.dat`` reports the norm before that
normalization. Check this value and convergence with increasing
``ExpandCoef`` to assess polynomial truncation. Energy conservation is an
additional check only for a time-independent Hamiltonian.

.. _Sec:realtime_krylov:

Krylov subspace method
----------------------

With ``TEKrylovDim`` :math:`= m > 0` in ``ModPara``
(:ref:`TEKrylovDim <Subsec:modpara_tekrylov>`), the propagator of each time step is
applied by the Krylov subspace method [#krylov]_ instead of by the Taylor expansion,
with the routines ``komega_expm_init`` and ``komega_expm_update`` of the bundled
:math:`K\omega` library. An orthonormal basis :math:`V_k` of the Krylov subspace

.. math::

 {\rm span}\{|\Phi\rangle, {\cal H}|\Phi\rangle, \cdots, {\cal H}^{k-1}|\Phi\rangle\}
 \qquad (k \le m)

of the state :math:`|\Phi\rangle = |\Phi(t_{n-1})\rangle` is built by the Lanczos process with full
orthogonalization, one product with the Hamiltonian per dimension, and

.. math::

 \exp (-i {\cal H} \tau)|\Phi\rangle \approx
 \| \Phi \| \, V_k \exp (-i T_k \tau)\, {\boldsymbol e}_1, \qquad T_k = V_k^\dagger {\cal H} V_k ,

where the exponential of the real symmetric tridiagonal matrix :math:`T_k` is computed by
diagonalization. After each product the error of covering the whole remaining part of the time
step is estimated; the dimension is increased until the estimate is within the tolerance.
If this is not the case at :math:`k = m`, the largest part :math:`\tau` of the remaining time whose estimate
is within its share of the tolerance is done (a sub-step), and a new subspace is built from
the result. The method thus chooses the number of the products in each time step from the
tolerance ``TEKrylovTol``, where the Taylor expansion has a fixed order:

* The tolerance is that of the error of one time step :math:`\Delta t_n` relative to the norm of the state.
  The errors of the steps add up; after :math:`N` steps the error is about :math:`N` times that of
  one step at most. The sum of the estimates of the sub-steps of each step is written to
  ``TEKrylov.dat`` (:ref:`Subsec:tekrylov`). It is an estimate, not a rigorous bound, and it does not
  contain the rounding errors: tolerances below about :math:`10^{-14}` are not meaningful.
* The approximation is unitary in exact arithmetic: the norm in ``Norm.dat`` stays one to the
  rounding error, whatever the tolerance is. It therefore does **not** show the error, as it does for
  the Taylor expansion; check the accuracy by repeating a calculation with another tolerance.
* A time step which is too long for the Taylor expansion of a given order makes that expansion
  diverge. The Krylov subspace method divides it into sub-steps instead. It stops with a message
  when a time step would take more than ``TEKrylovMaxIter`` products, or when no part of the time step
  can be done within the tolerance in ``TEKrylovDim`` dimensions (and when the Hamiltonian is found not
  to be Hermitian, a non-finite number appears, or the diagonalization in the subspace fails).
* The method keeps :math:`m` vectors of the dimension of the Hilbert space in addition to the three
  vectors of the Taylor expansion, and each product is followed by an orthogonalization against the
  vectors built so far in the sub-step (of the order of :math:`k` inner products and vector updates after the
  :math:`k`-th product). When the product with the Hamiltonian is cheap, the gain in time is therefore smaller
  than the gain in the number of the products.
* For a time-dependent Hamiltonian the conventions of the next section are unchanged: each time step uses one
  selected Hamiltonian, at the same time as the Taylor expansion does, and the two methods give the same state
  at the same time step. The Krylov subspace method computes the exponential of this frozen Hamiltonian
  accurately; it does not raise the order of the time discretization, which remains first order in the time step.
* The output, the observables and the restart are those of the Taylor expansion. A calculation can be
  restarted with the other method. The symmetry-sector time evolution (``TransSym``) is supported.

The following table shows the number of the products with the Hamiltonian for a quench of the 10-site
Hubbard chain at half filling (:math:`U/t = 4 \rightarrow 2`, dimension 63504) up to :math:`t = 2`, and the error of the
final state (the 2-norm of the difference from a reference computed with the Taylor expansion of the order 40
and :math:`\Delta t = 0.05`, which agrees with the Krylov subspace method with the tolerance :math:`10^{-14}`
to :math:`1.3 \times 10^{-13}`). ``TEKrylovTol`` is :math:`10^{-12}` unless noted. Both methods need one more
product per step for the energy.

.. csv-table::
   :header: "method", ":math:`\Delta t`", "products per step", "products in total", "error at :math:`t = 2`"

   "Taylor, order 10", "0.05", "10", "400", ":math:`9 \times 10^{-11}`"
   "Taylor, order 10", "0.1", "10", "200", ":math:`7 \times 10^{-8}`"
   "Taylor, order 10", "0.2", "10", "100", ":math:`5 \times 10^{-5}`"
   "Taylor, order 20", "0.2", "20", "200", ":math:`9 \times 10^{-12}`"
   "Taylor, order 20", "0.5", "20", "80", ":math:`9 \times 10^{-3}`"
   "Taylor, order 40", "0.5", "40", "160", ":math:`3 \times 10^{-14}`"
   "Taylor, order 40", "1", "40", "80", "1.3 (norm 5)"
   "Krylov, :math:`m = 20`", "0.05", "10", "400", ":math:`4 \times 10^{-12}`"
   "Krylov, :math:`m = 20`", "0.2", "15", "150", ":math:`7 \times 10^{-12}`"
   "Krylov, :math:`m = 20`", "0.5", "34 (2 sub-steps)", "136", ":math:`5 \times 10^{-13}`"
   "Krylov, :math:`m = 40`", "0.5", "22", "88", ":math:`2 \times 10^{-12}`"
   "Krylov, :math:`m = 40`", "1", "31", "62", ":math:`2 \times 10^{-12}`"
   "Krylov, :math:`m = 40`", "2", "64 (2 sub-steps)", "64", ":math:`1 \times 10^{-13}`"
   "Krylov, :math:`m = 20`, ``TEKrylovTol`` :math:`= 10^{-9}`", "0.2", "13", "130", ":math:`1 \times 10^{-9}`"
   "Krylov, :math:`m = 40`, ``TEKrylovTol`` :math:`= 10^{-9}`", "1", "27", "54", ":math:`8 \times 10^{-10}`"

For an error of :math:`10^{-11}` the Taylor expansion needs 160 - 200 products here when the order and the time step
are chosen well, and 400 with the order 10; the Krylov subspace method needs 62 - 150 without such a choice,
the fewer the longer the time step is. At short time steps (:math:`\Delta t = 0.05` here), which a rapidly varying
Hamiltonian or a fine output may require, the two methods cost the same.

.. [#krylov] T. J. Park and J. C. Light, J. Chem. Phys. **85**, 5870 (1986);
   Y. Saad, SIAM J. Numer. Anal. **29**, 209 (1992);
   M. Hochbruck and C. Lubich, SIAM J. Numer. Anal. **34**, 1911 (1997).

Time-dependent Hamiltonians
---------------------------

Each step uses one selected Hamiltonian for **all** Taylor powers,
including the first term (and for all the products of the Krylov subspace method). The time conventions are:

* ``TEOneBody`` / ``TETwoBody``: row 0 records the input state without
  propagation. Row :math:`n>0` propagates over
  :math:`\Delta t_n=t_n-t_{n-1}` with :math:`H(t_n)` (right endpoint),
  then reports the state and observables at :math:`t_n`.
  Equal consecutive times do not propagate the state.
* Raw-basis expert ``Laser``: step :math:`n` uses
  :math:`H(T_{\mathrm{init}}+n\Delta t)` and propagates for ``TimeSlice``,
  including step 0. Its output time is
  :math:`T_{\mathrm{init}}+(n+1)\Delta t`; energy uses the Hamiltonian
  selected for that step.
* Symmetry-sector ``Laser``: row 0 records the input state at ``Tinit``.
  Subsequent rows use the right-endpoint convention, as described in the
  ``TransSym`` file specification.

Standard-mode ``PumpType`` inputs that generate ``TEOneBody`` or
``TETwoBody`` follow the time-table convention, including laser pumps.
The raw expert ``Laser`` convention is distinct.

Increasing ``ExpandCoef`` improves the approximation of a frozen-H
exponential. It does not raise the order of the time discretization:
endpoint sampling is generally first order for smooth time-dependent H.
Compare successively smaller time steps at a fixed final time as well.
The same holds for the Krylov subspace method.
For example, :math:`H(t)=(1+t)K` has the exact propagator
:math:`\exp[-iK(T+T^2/2)]`; the right-endpoint error is proportional to
the step size even with a sufficiently high Taylor order.

Compatibility of earlier TE results
--------------------------------------

Releases 3.0.0 through 3.7.2 reused, in raw TE, the previous step's
:math:`H\psi` for the first Taylor term while applying the current H to
higher powers. A step that started without a prepared :math:`H\psi` did
not propagate the state. This happened in the first step of a new raw expert
``Laser`` run, and in the first step after resuming a raw TE run with
``ReStart`` = 2 or 3, even for a static Hamiltonian.
The correction changes time-dependent trajectories and resumed static
trajectories. Uninterrupted static time-table propagation is unchanged.
The correction preserves the time conventions described above.

The checkpoint format is unchanged. A resumed calculation now builds
:math:`H\psi` from the selected Hamiltonian and the saved state.
Reading a checkpoint produced by an earlier binary cannot undo errors
already accumulated in that state. Recompute affected trajectories from
their original initial state when corrected results are required.
