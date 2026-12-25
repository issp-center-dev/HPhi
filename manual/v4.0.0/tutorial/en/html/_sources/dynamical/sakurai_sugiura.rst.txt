Excitation energies and weights by the Sakurai-Sugiura method
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

A dynamical spectrum of a finite system is a sum of delta functions,

.. math::

 G(z) = \langle 0 | \hat{A}^\dagger (z - \hat{H})^{-1} \hat{A} | 0 \rangle
 = \sum_n \frac{|\langle n | \hat{A} | 0 \rangle|^2}{z - E_n} ,

and the usual calculation shows them with a broadening :math:`\eta`.
The Sakurai-Sugiura method gives the positions :math:`E_n` and the weights
:math:`|\langle n | \hat{A} | 0 \rangle|^2` themselves for the poles inside a circle of the
complex frequency plane. HPhi computes :math:`G(z)` at points on the circle with the
shifted BiCG method (one run for all the points) and extracts the poles and residues from
these values.

Here we compute the lowest excitations in the dynamical spin structure factor
:math:`S(q = \pi, \omega)` of the 12-site Heisenberg chain.
The files are in ``samples/tutorial_4.4``.

Ground state
""""""""""""

``stan1.in`` ::

 model = "Spin"
 method = "CG"
 lattice = "chain"
 L = 12
 J = 1.0
 2Sz = 0
 EigenvecIO = "out"

::

 HPhi -s stan1.in

The energy of the ground state is written in ``output/zvo_energy.dat``
(:math:`E_0 = -5.387390917445`).

Input files of the spectrum calculation
"""""""""""""""""""""""""""""""""""""""

The parameters of the Sakurai-Sugiura method are keywords of the expert mode
(the ``ModPara`` file). We let the standard mode write the input files
without running the calculation (``-sdry``) and add them.

``stan2.in`` ::

 model = "Spin"
 method = "CG"
 lattice = "chain"
 L = 12
 J = 1.0
 2Sz = 0
 LanczosEPS = 14
 CalcSpec = "Normal"
 SpectrumType = "SzSz"
 SpectrumQL = 0.5

::

 HPhi -sdry stan2.in

In ``modpara.def``, remove the lines of ``OmegaMax``, ``OmegaMin``, ``OmegaIm`` and ``NOmega``,
set ``OmegaOrg`` to the energy of the ground state, and add the circle
:math:`|\omega - 1.2| < 1.0`::

 OmegaOrg       -5.387390917445
 SSCenter       1.2
 SSRadius       1.0
 SSNumQuad      64
 SSNumMoment    16

With this ``OmegaOrg`` the frequencies are excitation energies :math:`\omega = E_n - E_0`.
``LanczosEPS = 14`` matters: the result cannot be more accurate than the Green's function.

::

 HPhi -e namelist.def

(``samples/tutorial_4.4/run.sh`` does all of this; it writes the modified file as ``modpara_ss.def``.)

Result
""""""

The standard output ends with ::

  Sakurai-Sugiura method: 2 eigenvalue(s) inside the circle, rank 3 of 16.
      #                     omega                Re[weight]                Im[weight]
      1     3.558475137026891e-01     9.937666119064277e+00    -3.190340287301702e-15
      2     1.791440436343101e+00     1.545455014223144e+00     7.385592124878488e-16

and the same numbers are in ``output/zvo_SSEigen.dat``, with the eigenvalues
:math:`E_n = \omega + E_0` in the last column.
Two excited states with a weight in :math:`S^z(q = \pi)|0\rangle` lie between
:math:`\omega = 0.2` and :math:`2.2`: the lowest one at :math:`\omega = 0.3558` carries the
weight 9.94, the next one at :math:`\omega = 1.7914` the weight 1.55.
(The last digits depend on the compiler and the libraries.)
``output/zvo_DynamicalGreen.dat`` holds :math:`G` at the 64 points of the circle.

How to trust the result
"""""""""""""""""""""""

*  The rank (3 here) must be smaller than ``SSNumMoment`` (16). It counts the poles inside
   and those just outside the circle. When it reaches ``SSNumMoment``, HPhi prints a warning
   and the eigenvalues are not reliable: increase ``SSNumMoment`` and ``SSNumQuad``.
*  Keep the circle small. The method is accurate for a few eigenvalues (up to about six) and
   loses accuracy quickly, without a message, when there are more with a weight inside.
*  Repeat with another circle, e.g. ``SSCenter 0.5`` and ``SSRadius 0.4`` around the first pole only,
   and compare (here the first pole and its weight are reproduced within :math:`10^{-12}`).
   The imaginary parts of the weights and of the eigenvalues, which should vanish, also show the
   size of the error.
*  Eigenvalues without a weight in :math:`\hat{A}|0\rangle` (other momenta, other total spin)
   do not appear, and a degenerate eigenvalue appears once with the sum of the weights.
*  The circle must not pass close to an eigenvalue.

This mode works with ``method = "CG"`` and ``"FullDiag"``. See the section of the ``ModPara``
file in the manual for the keywords.
