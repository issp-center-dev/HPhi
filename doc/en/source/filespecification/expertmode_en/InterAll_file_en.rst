.. highlight:: none

.. _Subsec:interall:

InterAll file
-------------

This file determines the values of generalized two-body interactions
integrals :math:`I_{ijkl\sigma_1\sigma_2\sigma_3\sigma_4}`,

.. math::

   {\mathcal H}+=\sum_{i,j,k,l}\sum_{\sigma_1,\sigma_2, \sigma_3, \sigma_4}
   I_{ijkl\sigma_1\sigma_2\sigma_3\sigma_4}c_{i\sigma_1}^{\dagger}c_{j\sigma_2}c_{k\sigma_3}^{\dagger}c_{l\sigma_4}.

For each off-diagonal term, read the eight indices as four (site, spin)
pairs ``A B C D``. Write its Hermitian conjugate as ``D C B A`` and
conjugate the coefficient (keep its real part and reverse the sign of its
imaginary part).
For spin, the conditions :math:`i=j` and :math:`k=l` must be satisfied.

Fermionic terms are interpreted in the operator order written above. For
:math:`\sigma\ne\tau`, reordering a spin-exchange product includes its
one-body contraction:

.. math::

   c^\dagger_{i\sigma}c_{j\tau}c^\dagger_{k\tau}c_{l\sigma}
   = \delta_{jk}c^\dagger_{i\sigma}c_{l\sigma}
     - c^\dagger_{i\sigma}c_{l\sigma}c^\dagger_{k\tau}c_{j\tau}.

When :math:`j=k` and :math:`i\ne l`, HPhi adds the one-body term to
``Transfer`` internally, with input coefficient :math:`-I` because the
Transfer Hamiltonian carries an overall minus sign. Do not also add this
contraction manually while retaining the original InterAll term.
The same rule applies to each ``TETwoBody`` time slice.

.. note::

   Earlier versions omitted this off-site contraction in the Hubbard, Kondo,
   and tJ families. Affected calculations need to be recomputed; continuing
   an old solver checkpoint does not repair the earlier calculation.
   Inputs already rewritten as spin-preserving bilinears plus the explicit
   one-body contraction remain valid.

.. note::

   HPhi v3.6.0 and later require this reversed order. Some v3.5.x
   spin-exchange inputs used ``B A D C`` for the conjugate when the two
   factors acted on separate sites. To migrate such a pair, change its
   conjugate row to ``D C B A`` and keep that row's conjugated coefficient.

This six-site spin-1/2 example specifies three independent Heisenberg bonds
with :math:`J=1` on sites (0, 1), (2, 3), and (4, 5). For a single
two-site bond, set ``NInterAll`` to 6 and keep the first six data rows.

::

    ====================== 
    NInterAll      18
    ====================== 
    ========zInterAll===== 
    ====================== 
    0    0    0    1    1    1    1    0   0.50  0.0
    1    0    1    1    0    1    0    0   0.50  0.0
    0    0    0    0    1    0    1    0   0.25  0.0
    0    0    0    0    1    1    1    1  -0.25  0.0
    0    1    0    1    1    0    1    0  -0.25  0.0
    0    1    0    1    1    1    1    1   0.25  0.0
    2    0    2    1    3    1    3    0   0.50  0.0
    3    0    3    1    2    1    2    0   0.50  0.0
    2    0    2    0    3    0    3    0   0.25  0.0
    2    0    2    0    3    1    3    1  -0.25  0.0
    2    1    2    1    3    0    3    0  -0.25  0.0
    2    1    2    1    3    1    3    1   0.25  0.0
    4    0    4    1    5    1    5    0   0.50  0.0
    5    0    5    1    4    1    4    0   0.50  0.0
    4    0    4    0    5    0    5    0   0.25  0.0
    4    0    4    0    5    1    5    1  -0.25  0.0
    4    1    4    1    5    0    5    0  -0.25  0.0
    4    1    4    1    5    1    5    1   0.25  0.0

.. _file_format_5:

File format
~~~~~~~~~~~

*  Line 1: Header

*  Line 2: [string01] [int01]

*  Lines 3-5: Header

*  Lines 6-:
   [int02] [int03] [int04] [int05] [int06] [int07] [int08] [int09] [double01] [double02].

.. _parameters_5:

Parameters
~~~~~~~~~~

*  [string01]

   **Type :** String (a blank parameter is not allowed)

   **Description :** A keyword for the total number of generalized
   two-body interactions. You can freely give a name to the keyword.

*  [int01]

   **Type :** Int (a blank parameter is not allowed)

   **Description :** An integer giving the total number of generalized
   two-body interactions.

*  [int02], [int04],
   [int06], [int08]

   **Type :** Int (a blank parameter is not allowed)

   **Description :** An integer giving a site index
   (:math:`0<=` [int02], [int04], [int06], [int08] :math:`<` ``Nsite``).

*  [int03], [int05],
   [int07], [int09]

   **Type :** Int (a blank parameter is not allowed)

   | **Description :** An integer giving a spin index:
   | 0: Up-spin,
   | 1: Down-spin.

*  [double01]

   **Type :** Double (a blank parameter is not allowed)

   **Description :** A value for a real part of
   :math:`I_{ijkl\sigma_1\sigma_2\sigma_3\sigma_4}`.

*  [double02]

   **Type :** Double (a blank parameter is not allowed)

   **Description :** A value for an imaginary part of
   :math:`I_{ijkl\sigma_1\sigma_2\sigma_3\sigma_4}`.

.. _use_rules_5:

Use rules
~~~~~~~~~

*  Headers cannot be omitted.

*  For ``SpinlessFermion`` and ``SpinlessFermionGC``, set all spin indices
   to 0. Without ``TransSym``, ``InterAll`` accepts diagonal products such
   as :math:`n_i n_j`. For an off-diagonal product, use
   :ref:`NBodyInterAll <Subsec:nbodyinterall>`: prefix the row with ``2``
   and place its Hermitian conjugate on the next row, also prefixed with
   ``2``. This alternative is unavailable in time evolution. With
   ``TransSym``, symmetry-compatible off-diagonal ``InterAll`` pairs are
   supported directly.

*  Since the Hamiltonian must be Hermitian, the relation
   :math:`I_{ijkl\sigma_1\sigma_2\sigma_3\sigma_4}=I_{lkji\sigma_4\sigma_3\sigma_2\sigma_1}^{\dagger}`
   must be satisfied. A program is terminated when this relation is
   broken. It is noted that the term of the Hermitian conjugate for
   :math:`I_{ijkl\sigma_1\sigma_2\sigma_3\sigma_4}c_{i\sigma_1}^{\dagger}c_{j\sigma_2}c_{k\sigma_3}^{\dagger}c_{l\sigma_4}`
   should be inputted as
   :math:`I_{lkji\sigma_4\sigma_3\sigma_2\sigma_1}`
   :math:`c_{l\sigma_4}^{\dagger}c_{k\sigma_3}c_{j\sigma_2}^{\dagger}c_{i\sigma_1}`.

*  A program is terminated when the conditions :math:`i=j` and
   :math:`k=l` are not satisfied for the spin model.

*  HPhi adds the coefficients of rows with the same site and spin indices
   in the same order. For a ``Spin`` calculation at fixed total :math:`S^z`
   without ``TransSym``, each row with a nonzero summed coefficient must satisfy
   :math:`\sigma_1+\sigma_3=\sigma_2+\sigma_4`.
   For spin 1/2, omit the same-site products :math:`(S_i^+)^2` and
   :math:`(S_i^-)^2` because they are zero. The same-site product
   :math:`S_i^+ S_i^-` is a valid diagonal projector. For a Hamiltonian
   with nonzero terms that change total :math:`S^z`, use ``SpinGC`` and omit ``2Sz``.

*  A program is terminated when [int01] is different
   from the total number of generalized two-body interactions defined in
   this file.

*  A program is terminated when
   [int02]-[int09] are outside
   the range of the defined values.

.. raw:: latex

   \newpage
