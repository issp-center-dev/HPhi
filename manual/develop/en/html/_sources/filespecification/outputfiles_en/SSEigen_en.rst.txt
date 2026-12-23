.. highlight:: none

.. _Subsec:sseigen:

SSEigen.dat
-----------

This file is outputted in the Sakurai-Sugiura mode of the calculation of the
dynamical Green's function (``SSNumQuad`` :math:`>0` in the
:ref:`ModPara <Subsec:modpara_ss>` file). It contains the poles of the
Green's function inside the circle, i.e. the eigenvalues to which the
excited state has a weight, and their residues (weights).
An example of the file is as follows.

::

    # Sakurai-Sugiura method: poles and residues of the dynamical Green's function
    # center 1.200000000000000e+00 0.000000000000000e+00 radius 1.000000000000000e+00 (frequencies relative to OmegaOrg = -5.387390917445125e+00)
    # SSNumQuad 64 SSNumMoment 16 SSTol 1.000e-12
    # NumEigen 2 Rank 3
    # Re[omega] Im[omega] Re[weight] Im[weight] Energy(=Re[omega]+OmegaOrg)
    3.558475137026891e-01 1.480760326197277e-16 9.937666119064277e+00 -3.190340287301702e-15 -5.031543403742436e+00
    1.791440436343101e+00 -1.557321715240573e-16 1.545455014223144e+00 7.385592124878488e-16 -3.595950481102024e+00

File name
~~~~~~~~~

*  ##_SSEigen.dat

## indicates [string02] in a ModPara file.

File format
~~~~~~~~~~~

*  Lines 1-5: Header. Line 2: the center and the radius of the circle and the real part of
   ``OmegaOrg``. Line 3: the parameters. Line 4: ``NumEigen`` :math:`[`\ int01\ :math:`]`
   ``Rank`` :math:`[`\ int02\ :math:`]`.

*  Lines 6-: :math:`[`\ double01\ :math:`]` :math:`[`\ double02\ :math:`]`
   :math:`[`\ double03\ :math:`]` :math:`[`\ double04\ :math:`]` :math:`[`\ double05\ :math:`]`

Parameters
~~~~~~~~~~

*  :math:`[`\ int01\ :math:`]`

   **Type :** Int

   **Description :** The number of the eigenvalues found inside the circle
   (the number of the following lines).

*  :math:`[`\ int02\ :math:`]`

   **Type :** Int

   **Description :** The numerical rank of the Hankel matrix. It counts also the
   eigenvalues just outside the circle. When it equals ``SSNumMoment``, the line ends
   with a warning and the result must not be trusted.

*  :math:`[`\ double01\ :math:`]`, :math:`[`\ double02\ :math:`]`

   **Type :** Double

   **Description :** The real and imaginary parts of the pole, as a frequency
   measured from the real part of ``OmegaOrg``. They are sorted by the real part.
   The imaginary part vanishes for a Hermitian Hamiltonian; its size indicates the error.

*  :math:`[`\ double03\ :math:`]`, :math:`[`\ double04\ :math:`]`

   **Type :** Double

   **Description :** The real and imaginary parts of the residue
   :math:`\langle \Phi | \hat{B}^\dagger | n \rangle \langle n | \hat{A} | \Phi \rangle`
   (:math:`|\langle n | \hat{A} | \Phi \rangle|^2` without bra operators).
   For a degenerate eigenvalue it is the sum over the degenerate states.

*  :math:`[`\ double05\ :math:`]`

   **Type :** Double

   **Description :** The eigenvalue of the Hamiltonian,
   :math:`[`\ double01\ :math:`]` + the real part of ``OmegaOrg``.
