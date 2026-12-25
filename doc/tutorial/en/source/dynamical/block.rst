Green's functions of several operators with the shifted block BiCG method
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

A matrix of dynamical Green's functions,

.. math::

 G_{ij}(z) = \langle 0 | \hat{A}_i^\dagger (z - \hat{H})^{-1} \hat{A}_j | 0 \rangle ,

needs the solution of one linear equation :math:`(z - \hat{H}) |x_j\rangle = \hat{A}_j |0\rangle`
for each operator :math:`\hat{A}_j`. By default HPhi solves them one after another with the
shifted BiCG method. With ``SpectrumBlock = 1`` in the ``ModPara`` file they are solved together
with the shifted block BiCG method, in which all the right-hand sides share one (block) Krylov subspace.
The results are the same; what changes is the number of products with the Hamiltonian.

Here we compute :math:`G_{ij}(z)` with :math:`\hat{A}_i = \hat{S}^z_i` at the sites
:math:`i = 0, 1, 2, 3` of the 12-site Heisenberg chain in both ways and compare them.
The files are in ``samples/tutorial_4.6``, and ``run.sh`` there does all the steps below
(``sh run.sh /path/to/HPhi``).

Ground state and input files
""""""""""""""""""""""""""""

The ground state is computed with ``stan1.in`` (its vector is saved by ``EigenvecIO = "out"``),
and the input files of a spectrum calculation are written by the standard mode
without running it (``-sdry``) with ``stan2.in``. ::

 HPhi -s stan1.in
 HPhi -sdry stan2.in

Several operators in one run are a function of the expert mode
(``SpectrumLoopExct``, ``SpectrumNumOp`` and ``SpectrumNumBra`` in the ``ModPara`` file).
Operator set 0 is the file named in the namelist; the sets 1, 2, 3 are the files
``pair_ex_1.def``, ``pair_ex_2.def``, ``pair_ex_3.def`` in the working directory, and the bra operators
are ``pair_ex_bra_0.def`` (named in the namelist) to ``pair_ex_bra_3.def``.
These eight files are not made by the standard mode: ``run.sh`` writes them
(``pair_ex_i.def`` and ``pair_ex_bra_i.def`` have the same contents, for the site :math:`i = 0, 1, 2, 3`).
All of them have the format of the ``PairExcitation`` file; :math:`\hat{S}^z_1`, for example, is ::

 =============================================
 NPairExcitation 2
 =============================================
 ======== S^z at site 1 ======================
 =============================================
 1 0 1 0 1  0.5 0.0
 1 1 1 1 1 -0.5 0.0

(the first and the third number of the last two lines are the site; the files of the other sites have
0, 2 or 3 there). In ``namelist.def``, replace the lines of ``PairExcitation`` and ``SpectrumVec`` by ::

 PairExcitation pair_ex_0.def
 PairExcitationBra pair_ex_bra_0.def
 SpectrumVec zvo_eigenvec

and in ``modpara.def`` replace the lines of ``OmegaOrg``, ``OmegaMax``, ``OmegaMin``, ``OmegaIm``
and ``NOmega`` by ::

 OmegaMin       -1.0
 OmegaMax       5.0
 NOmega         120
 OmegaIm        0.1
 SpectrumLoopExct 1
 SpectrumNumOp  4
 SpectrumNumBra 4

``SpectrumLoopExct 1`` selects the first eigenstate (the ground state); in this mode the
frequencies are measured from its energy, :math:`z = \omega + E_0 + i \eta` with
:math:`-1 \le \omega < 5` and :math:`\eta = 0.1`.

Reference: one solve for each operator
""""""""""""""""""""""""""""""""""""""

::

 HPhi -e namelist.def

This run solves four linear equations with the shifted BiCG method and writes the sixteen files
``output/zvo_DynamicalGreen_0_j_i.dat`` (ket operator :math:`j`, bra operator :math:`i`).
``run.sh`` copies them to ``output/one/`` and keeps the standard output of this run in
``output/std_one.out`` (that of the block solve below in ``output/std_block.out``; by hand, redirect
it in the same way, e.g. ``HPhi -e namelist.def > output/std_one.out``).
The standard output has one line ``BiCG residual summary: last_iter=...`` for each solve:
here between 420 and 431 iterations each, 3402 products with the Hamiltonian in total (two in each iteration).

Block solve
"""""""""""

Add one line to ``modpara.def`` ::

 SpectrumBlock  1

and run again. The four kets :math:`\hat{S}^z_j |0\rangle` are now the right-hand sides of one
solve, which is reported in the standard output::

 #####  Spectrum calculation with block BiCG  #####

   Block of 4 right-hand sides (operator sets 0 1 2 3), 4 projections.
 ...
   Block BiCG: converged in 331 iterations (2648 products with the Hamiltonian); Frobenius norm of the residual block <= 9.173e-13.

and in ``output/zvo_SpectrumBlock.dat``::

 # idx  n_op  n_block  n_single  n_zero  iteration  status  products_block  products_single  residual_block
     0     4     4     0     0       331      0           2648              0     9.172515047925972e-13

The sixteen files are written again. ``run.sh`` compares them with the reference and prints the
numbers of products::

 Maximum difference between one-by-one and block: 0.0e+00
 Products with the Hamiltonian, one by one: 3402
 Products with the Hamiltonian, block     : 2648 (331 iterations of a block of 4)

(the files have ten digits after the decimal point, and the iteration counts can differ by a few
with another compiler or number of processes).
At :math:`\omega = 0.5`, for example, both give
:math:`G_{00} = 0.11058 - 0.25572 i` and :math:`G_{01} = -0.23483 + 0.23384 i`.
By the translation symmetry :math:`G_{ij}` depends only on :math:`i - j`: the files
``0_0_0`` and ``0_1_1``, or ``0_1_0``, ``0_2_1`` and ``0_3_2``, agree to about seven digits, which is the
accuracy of the ground state computed with the default convergence criterion.

When does the block solve pay off?
""""""""""""""""""""""""""""""""""

In this example the block solve needs 22 % fewer products. This is not a general rule: the gain depends on the
model, on the number of operators, on :math:`\eta` and on the size of the Hilbert space
(here its dimension is only 924, and the block Krylov subspace comes close to it).
For larger systems and a few operators the number of products is often about the same as that of the
one-by-one solves, and each block iteration needs additional inner products,
so that the block solve can take longer; see the table in the section of ``SpectrumBlock`` in the
manual (the ``ModPara`` file). ``output/zvo_SpectrumBlock.dat`` shows the number of products of a run,
so that the two ways can be compared on a small case before a large calculation.

Two cases are handled automatically, and reported in the standard output and in
``zvo_SpectrumBlock.dat``:

- Operators whose kets are linearly dependent (the same operator twice, or :math:`\hat{S}^z_i` at
  all the twelve sites here, whose sum annihilates the ground state) cannot be in one block:
  the dependent ones are solved alone.
- If the block solve does not converge, every ket is solved alone, as without ``SpectrumBlock``.
