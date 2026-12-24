#!/bin/sh
set -e
# 1. ground state
"$1" -s stan1.in
E0=$(awk '$1 == "Energy" {print $2; exit}' output/zvo_energy.dat)
# 2. input files of the spectrum calculation (standard mode, dry run)
"$1" -sdry stan2.in
# The frequencies are measured from the ground-state energy: 0 <= omega <= 6,
# with the Lorentzian width eta = 0.1.
grep -v -e '^OmegaOrg' -e '^OmegaMax' -e '^OmegaMin' -e '^OmegaIm' -e '^NOmega' modpara.def > modpara_bicg.def
cat >> modpara_bicg.def <<END
OmegaOrg       ${E0}
OmegaMin       0.0
OmegaMax       6.0
NOmega         300
OmegaIm        0.1
END
# 3. reference: the shifted BiCG method
sed -e 's/modpara.def/modpara_bicg.def/' namelist.def > namelist_bicg.def
"$1" -e namelist_bicg.def
cp output/zvo_DynamicalGreen.dat output/zvo_DynamicalGreen_bicg.dat
# 4. kernel polynomial method without a kernel: with enough moments it is the
#    same function. The Chebyshev moments are saved in output/zvo_KPMMoments.dat.
cat modpara_bicg.def > modpara_kpm.def
cat >> modpara_kpm.def <<END
KPMNumMoment   1200
KPMKernel      0
END
sed -e 's/modpara.def/modpara_kpm.def/' namelist.def > namelist_kpm.def
"$1" -e namelist_kpm.def
cp output/zvo_DynamicalGreen.dat output/zvo_DynamicalGreen_kpm.dat
paste output/zvo_DynamicalGreen_bicg.dat output/zvo_DynamicalGreen_kpm.dat | awk '
  { dr = $3 - $7; di = $4 - $8; d = sqrt(dr * dr + di * di); if (d > m) m = d }
  END { printf "Maximum difference between BiCG and KPM (no kernel): %.1e\n", m }'
# 5. Jackson kernel with 200 of the saved moments and OmegaIm = 0, recomputed
#    from the file (CalcSpec = 2 in CalcMod): no product with the Hamiltonian.
grep -v -e '^OmegaIm' -e '^KPM' modpara_kpm.def > modpara_jackson.def
cat >> modpara_jackson.def <<END
OmegaIm        0.0
KPMNumMoment   200
KPMKernel      1
END
sed -e 's/^\( *CalcSpec\) .*/\1 2/' calcmod.def > calcmod_recalc.def
sed -e 's/modpara.def/modpara_jackson.def/' -e 's/calcmod.def/calcmod_recalc.def/' namelist.def > namelist_jackson.def
"$1" -e namelist_jackson.def
cp output/zvo_DynamicalGreen.dat output/zvo_DynamicalGreen_jackson.dat
