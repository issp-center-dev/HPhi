Spectrum by the kernel polynomial method
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The kernel polynomial method (KPM) expands the dynamical Green's function

.. math::

 G(z) = \langle 0 | \hat{A}^\dagger (z - \hat{H})^{-1} \hat{A} | 0 \rangle

in Chebyshev polynomials of the Hamiltonian. The number of matrix-vector products is fixed
by the number of moments (there is no convergence criterion), the resolution is controlled by this
number, and the moments can be saved and reused for another frequency grid or another broadening.

Here we compute the dynamical spin structure factor
:math:`S(q = \pi, \omega)` of the 12-site Heisenberg chain in three ways:
with the shifted BiCG method (the default of ``method = "CG"``), with the KPM without a kernel,
which reproduces the BiCG result, and with the Jackson kernel.
The files are in ``samples/tutorial_4.5``, and ``run.sh`` there does all the steps below
(``sh run.sh /path/to/HPhi``).

Ground state and input files
""""""""""""""""""""""""""""

The ground state is computed with ``stan1.in``, and the input files of the spectrum
calculation are written by the standard mode without running it (``-sdry``) with ``stan2.in``.
Both files are those of the :doc:`previous tutorial <sakurai_sugiura>`. ::

 HPhi -s stan1.in
 HPhi -sdry stan2.in

The energy of the ground state is written in ``output/zvo_energy.dat``
(:math:`E_0 = -5.387390917445`).
The parameters of the KPM are keywords of the expert mode (the ``ModPara`` file).

Reference: shifted BiCG method
""""""""""""""""""""""""""""""

In ``modpara.def``, replace the lines of ``OmegaOrg``, ``OmegaMax``, ``OmegaMin``, ``OmegaIm`` and ``NOmega`` by ::

 OmegaOrg       -5.387390917445
 OmegaMin       0.0
 OmegaMax       6.0
 NOmega         300
 OmegaIm        0.1

The frequencies are then excitation energies, :math:`z = \omega + E_0 + i \eta` with
:math:`0 \le \omega \le 6` and :math:`\eta = 0.1`. ::

 HPhi -e namelist.def
 cp output/zvo_DynamicalGreen.dat output/zvo_DynamicalGreen_bicg.dat

KPM without a kernel
""""""""""""""""""""

Add two lines to ``modpara.def`` (keep the five lines above) ::

 KPMNumMoment   1200
 KPMKernel      0

and run again. ::

 HPhi -e namelist.def
 cp output/zvo_DynamicalGreen.dat output/zvo_DynamicalGreen_kpm.dat

``KPMNumMoment`` :math:`>0` switches the calculation to the KPM. The standard output shows ::

   Spectral bounds estimated by 28 Lanczos steps from a random vector:
     Ritz values : -5.3873909168e+00 ... 2.9999855401e+00
     KPMEmin     : -5.8067597397e+00
     KPMEmax     : 3.4193543630e+00
   Start: Calculate the Chebyshev moments.
     KPMNumMoment : 1200 (two moments from each product, 600 products)

All the eigenvalues must lie in the interval [``KPMEmin``, ``KPMEmax``]. Since we did not give it,
HPhi estimated it by a short Lanczos run and widened it by 5 % on each side
(the numbers depend on the random vector, i.e. on the number of processes;
give ``KPMEmin`` and ``KPMEmax`` to fix them).
The 1200 moments took 600 products with the Hamiltonian; they are saved in
``output/zvo_KPMMoments.dat``.

Without a kernel the series converges to the exact :math:`G(z)` at the complex frequencies
:math:`z`, with an error which decreases like :math:`e^{-N \eta / a}`
(:math:`a`: half of the width of the interval, here 4.66; :math:`N \eta / a = 26`).
The two files therefore agree ::

 paste output/zvo_DynamicalGreen_bicg.dat output/zvo_DynamicalGreen_kpm.dat | \
 awk '{dr = $3 - $7; di = $4 - $8; d = sqrt(dr * dr + di * di); if (d > m) m = d}
      END {printf "Maximum difference between BiCG and KPM (no kernel): %.1e\n", m}'

 Maximum difference between BiCG and KPM (no kernel): 1.0e-10

to the number of digits in the files (:math:`|G|` is of the order of 100 at the first peak).
With too few moments for the given :math:`\eta` (try ``KPMNumMoment 200``) the truncated series
oscillates around the exact function: this is what a kernel is for.

Jackson kernel, from the saved moments
""""""""""""""""""""""""""""""""""""""

With the Jackson kernel (``KPMKernel 1``, the default) the spectrum is positive and smooth
for any number of moments, and each delta function becomes a nearly Gaussian peak whose width
is about :math:`\pi a / N` at the center of the interval, and smaller towards its ends.
This broadening replaces :math:`\eta`, so that we set ``OmegaIm`` to 0.
The moments need not be computed again: set ``CalcSpec`` to 2 in ``calcmod.def``,
and in ``modpara.def`` change the values of the three existing lines of
``OmegaIm``, ``KPMNumMoment`` and ``KPMKernel`` to ::

 OmegaIm        0.0
 KPMNumMoment   200
 KPMKernel      1

(Replace the lines, do not append them: each keyword must appear once.
In particular, a second ``OmegaIm`` line would be added to the first one.)
``KPMNumMoment`` may be any number up to that of the saved moments. ::

 HPhi -e namelist.def
 cp output/zvo_DynamicalGreen.dat output/zvo_DynamicalGreen_jackson.dat

This run reads ``output/zvo_KPMMoments.dat`` and makes no product with the Hamiltonian ::

   Start: Input the Chebyshev moments.
   End:   Input the Chebyshev moments.

   Kernel polynomial method:
     Kernel            : Jackson
     Scaled interval   : [-5.8528903102e+00, 3.4654849335e+00]
     Energy resolution : about 7.319e-02 at the center of the interval (pi a / KPMNumMoment),
                         in addition to Im[omega]

Plot the spectra, :math:`-{\rm Im}\, G / \pi` (the fourth column) against :math:`\omega` (the first column)::

 gnuplot> plot "output/zvo_DynamicalGreen_bicg.dat" u 1:(-$4/pi) w l, \
               "output/zvo_DynamicalGreen_jackson.dat" u 1:(-$4/pi) w l

The peaks are at the same positions: the lowest excitation at :math:`\omega = 0.356` and the next one
at :math:`\omega = 1.79` (see the :doc:`previous tutorial <sakurai_sugiura>` for their exact positions and weights),
Lorentzian in the first file and nearly Gaussian in the second one.
The integral of the Jackson spectrum over all frequencies is :math:`\mu_0 = \langle 0|\hat{A}^\dagger \hat{A}|0\rangle = 11.79`,
the :math:`n = 0` moment in ``output/zvo_KPMMoments.dat``.

Remarks
"""""""

*  The resolution is :math:`\propto a / N`: choose ``KPMNumMoment`` from the resolution you need.
   The cost is ``KPMNumMoment``/2 products (rounded up for an odd number), and
   ``KPMNumMoment`` - 1 products when bra operators are given.
*  An interval which does not contain all the eigenvalues makes the recursion diverge.
   HPhi then stops with a message which asks for a wider interval; nothing is written.
   If you are not sure about an automatic interval, repeat with a wider one given by hand:
   the spectrum must not change beyond the resolution.
*  ``KPMKernel 2`` (Lorentz kernel, parameter ``KPMLambda``) gives a nearly Lorentzian broadening instead.
*  Only ``method = "CG"`` and a single spectrum are supported. See the section of the ``ModPara``
   file in the manual for the keywords and the limits, and that of ``KPMMoments.dat`` for the file format.
