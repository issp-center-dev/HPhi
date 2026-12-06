.. highlight:: none

.. _Subsec:dynamicalG:

DynamicalGreen.dat
------------------

This file is the outputted file for calculating the dynamical Green’s
function. An example of the file format is as follows.

.. _file_name_20:

File name
~~~~~~~~~

*  ##_DynamicalGreen.dat

## indicates [string02] in a ModPara file.

When the finite-temperature eigenstate loop and the multiple-operator /
multiple-bra modes are enabled (``SpectrumLoopExct``, ``SpectrumNumOp``,
``SpectrumNumBra`` in the :ref:`ModPara <Subsec:modpara>` file), one file is
written per ``(eigenstate, ket operator, bra)`` combination and the
zero-based indices are appended to the file name:

*  ##_DynamicalGreen\_\ *idx*\ .dat — eigenstate *idx*
   (``SpectrumLoopExct``).

*  ##_DynamicalGreen\_\ *idx*\ \_\ *op*\ .dat — eigenstate *idx*, ket operator
   set *op* (``SpectrumNumOp``).

*  ##_DynamicalGreen\_\ *idx*\ \_\ *op*\ \_\ *bra*\ .dat — eigenstate *idx*,
   ket operator set *op*, bra operator set *bra* (``SpectrumNumBra``).

The file format described below is identical for all of these variants.

With ``SpectrumProjectWindow``\ :math:`>0` (projected spectrum), the spectra
contain only the part orthogonal to the eigenstates within the window, and the
removed terms are written to

*  ##_ProjectedWeight\_\ *idx*\ \_\ *op*\ \_\ *bra*\ .dat — one line
   ``m  E_m  Re(w)  Im(w)`` per eigenstate :math:`m` within the window of
   eigenstate *idx*, with
   :math:`w=\langle m|B|idx\rangle^{*}\langle m|A|idx\rangle`. The full spectrum is
   :math:`G(z)=G_Q(z)+\sum_m w/(z-E_m)`, where :math:`z` is the frequency including
   the shift of eigenstate *idx*,

   .. math::

      z = E_{idx} + [\text{double01}] + i\,([\text{double02}] + \eta).

   Here :math:`\eta` is the imaginary part of the shift ``OmegaOrg`` used in the run:
   the imaginary part of ``OmegaOrg`` plus ``OmegaIm``, or, when neither is given,
   :math:`\mathrm{Re}(` ``OmegaMax`` :math:`-` ``OmegaMin`` :math:`)/N_{\omega}`. The
   eigenstate loop replaces only the real part of ``OmegaOrg`` by :math:`E_{idx}`;
   [double01] and [double02] do not include :math:`\eta`.

.. _file_format_44:

File format
~~~~~~~~~~~

*  Lines 1-:
   [double01]  [double02]  [double03]  [double04]

.. _parameters_42:

Parameters
~~~~~~~~~~

*  [double01], [double02]

   **Type :** Double

   | **Description :** The value of the frequency :math:`z`.
   | [double01] and [double02]
     are a real and an imaginary part of :math:`z`, respectively.

*  [double03], [double04]

   **Type :** Double

   | **Description:** The value of dynamical Green’s functions
     :math:`G(z)`.
   | [double03] and [double04]
     are a real and an imaginary part of :math:`G(z)`, respectively.

.. raw:: latex

   \newpage