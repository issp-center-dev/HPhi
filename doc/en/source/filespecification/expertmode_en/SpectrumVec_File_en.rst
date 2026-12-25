.. highlight:: none

.. _Subsec:spectrumvec:

SpectrumVec File 
----------------

The header of the input file for the initial vector to calculate the
dynamical Green’s functions is defined. The file name and the file
format (binary type) are as follows.

File name
~~~~~~~~~

*  ##_rank_$$.dat

## is the prefix given by ``SpectrumVec`` in the namelist, and $$ is the
rank number.

.. _fulldiag-spectrum:

Spectrum of one FullDiag eigenstate
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

1. In a single-process LAPACK run (``CalcType 2``, ``Solver 0``), set
   ``OutputEigenVec 1`` and ``CalcSpec 0`` in CalcMod. For the default
   output prefix the ground-state vector is ``output/zvo_eigenvec_0_rank_0.dat``.
2. Keep the Hamiltonian and set ``CalcSpec 1`` in CalcMod. In the
   namelist, add ``SpectrumVec zvo_eigenvec_0`` and the desired
   ``PairExcitation`` or ``SingleExcitation`` file. A different saved
   eigenstate can be selected by changing the index in the prefix.
3. In ModPara, specify both ``OmegaMin`` and ``OmegaMax``, and set
   ``NOmega`` to the number of frequencies. To measure excitation
   energies from the selected eigenstate, use its energy as the real
   part of ``OmegaOrg`` and the broadening as the imaginary part. For
   example, ``OmegaOrg -0.75 0.1`` with ``OmegaMin 0``, ``OmegaMax 2``,
   and ``NOmega 4`` samples offsets 0, 0.5, 1, and 1.5.

Run ``HPhi -e namelist.def`` once to save the eigenvectors and once to compute the spectrum.
The spectrum is written to ``output/zvo_DynamicalGreen.dat``. In Standard
mode, use ``method = "FullDiag"`` and ``EigenVecIO = "out"`` for the first
run, then ``CalcSpec = "Normal"`` and the desired ``SpectrumType`` for
the second. Standard mode supplies the frequency bounds in the generated
ModPara file.

.. _file_format_17:
.. _parameters_17:

Binary file format
~~~~~~~~~~~~~~~~~~

The spectrum reader expects the fields of :ref:`eigenvec.dat <Subsec:eigenvec>`
in the following order.

1. The saved step (``int``, zero for FullDiag).
2. The vector dimension :math:`D` (``unsigned long int``).
3. :math:`D+1` values of type ``complex double``. The coefficients occupy
   elements 1 through :math:`D` and element 0 is unused.

.. raw:: latex

   \newpage
