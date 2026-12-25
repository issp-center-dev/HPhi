.. highlight:: none

.. _Subsec:kpmmoments:

KPMMoments.dat
--------------

This file is outputted when the dynamical Green's function is calculated by the
kernel polynomial method (``KPMNumMoment`` :math:`>0` in the
:ref:`ModPara <Subsec:modpara_kpm>` file) with ``CalcSpec`` 1. It contains the
Chebyshev moments and the interval of the energy which was used for them, and it is the
input of a recalculation of the spectrum with ``CalcSpec`` 2
(another frequency grid, ``OmegaIm``, kernel, or fewer moments; no matrix-vector product).
An example of the file is as follows.

::

    # Kernel polynomial method: Chebyshev moments mu_n = <B phi| T_n((H - b) / a) |A phi>
    # a = (KPMEmax - KPMEmin) (1 + KPMMargin) / 2, b = (KPMEmax + KPMEmin) / 2
    KPMNumMoment 400
    KPMEmin -5.76869877035160979e+00
    KPMEmax 3.38130122964839057e+00
    KPMMargin 1.00000000000000002e-02
    OffDiagonal 0
    # n Re[mu_n] Im[mu_n]
    0 2.99999999999999822e+00 0.00000000000000000e+00
    1 -2.26400730869358435e+00 0.00000000000000000e+00
    2 6.26838338882174298e-01 0.00000000000000000e+00
    ...

File name
~~~~~~~~~

*  ##_KPMMoments.dat

## indicates [string02] in a ModPara file.

File format
~~~~~~~~~~~

*  Lines 1-2: Header.

*  Line 3: ``KPMNumMoment`` :math:`[`\ int01\ :math:`]`

*  Line 4: ``KPMEmin`` :math:`[`\ double01\ :math:`]`

*  Line 5: ``KPMEmax`` :math:`[`\ double02\ :math:`]`

*  Line 6: ``KPMMargin`` :math:`[`\ double03\ :math:`]`

*  Line 7: ``OffDiagonal`` :math:`[`\ int02\ :math:`]`

*  Line 8: Header.

*  Lines 9-: :math:`[`\ int03\ :math:`]` :math:`[`\ double04\ :math:`]` :math:`[`\ double05\ :math:`]`

What a recalculation requires
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

With ``CalcSpec`` 2 the whole file is checked, also when fewer moments are requested
than it holds, and the calculation stops with an error message unless

*  the five lines ``KPMNumMoment``, ``KPMEmin``, ``KPMEmax``, ``KPMMargin`` and ``OffDiagonal`` come in this order,
   each with one value: :math:`N \ge 2` (an integer, not smaller than ``KPMNumMoment`` of ModPara),
   ``KPMEmin`` :math:`<` ``KPMEmax``, ``KPMMargin`` :math:`\ge 0`
   (with a finite half-width :math:`a` whose inverse is finite as well), ``OffDiagonal`` 0 or 1;
*  they are followed by exactly :math:`N` lines with the index :math:`0, 1, \cdots, N-1` in this order
   and two finite numbers, without further columns;
*  there is nothing else in the file. Lines which begin with ``#`` and blank lines are allowed anywhere
   (also after the last moment), the line ends may be LF or CRLF, and the last line need not end with a line end.
   An empty file, a file which contains a NUL byte and a file larger than 1 GiB are refused,
   and so is a path which is not a regular file (a directory, a FIFO, a device).

When the excited state vanishes (the operator annihilates the input vector), HPhi writes a file
in which all the moments are zero (``OffDiagonal`` is still 1 when bra operators were given), with an additional comment line and with the interval
:math:`[-1, 1]` if ``KPMEmin`` and ``KPMEmax`` are not given; a recalculation then gives the zero spectrum.

Parameters
~~~~~~~~~~

*  :math:`[`\ int01\ :math:`]`

   **Type :** Int

   **Description :** The number :math:`N` of the moments (the number of the lines from line 9).

*  :math:`[`\ double01\ :math:`]`, :math:`[`\ double02\ :math:`]`, :math:`[`\ double03\ :math:`]`

   **Type :** Double

   **Description :** The interval of the energy and the margin which define the scaled
   Hamiltonian :math:`\tilde{\cal H} = (\hat{\cal H} - b) / a`,
   :math:`a = ([`\ double02\ :math:`] - [`\ double01\ :math:`]) (1 + [`\ double03\ :math:`]) / 2`,
   :math:`b = ([`\ double02\ :math:`] + [`\ double01\ :math:`]) / 2`: the values of
   ``KPMEmin``, ``KPMEmax`` and ``KPMMargin``, or the interval which HPhi estimated.
   Scientific notation with 17 digits after the decimal point preserves these values for recalculation.

*  :math:`[`\ int02\ :math:`]`

   **Type :** Int

   **Description :** 1 when bra operators were supplied explicitly, even if they match the ket operators, and 0 otherwise.
   The recalculation does not use it (it must be 0 or 1).

*  :math:`[`\ int03\ :math:`]`

   **Type :** Int

   **Description :** The index :math:`n` of the moment (:math:`0, 1, \cdots, N-1`).

*  :math:`[`\ double04\ :math:`]`, :math:`[`\ double05\ :math:`]`

   **Type :** Double

   **Description :** The real and imaginary parts of
   :math:`\mu_n = \langle \Phi | \hat{B}^\dagger\, T_n(\tilde{\cal H})\, \hat{A} | \Phi \rangle`.
   :math:`\mu_0` is :math:`\langle \Phi | \hat{B}^\dagger \hat{A} | \Phi \rangle`, the integral of the spectrum
   (the squared norm of the excited state without bra operators, in which case all the moments are real).
