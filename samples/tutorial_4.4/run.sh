#!/bin/sh
set -e
# 1. ground state
"$1" -s stan1.in
E0=$(awk '$1 == "Energy" {print $2; exit}' output/zvo_energy.dat)
# 2. input files of the spectrum calculation (standard mode, dry run)
"$1" -sdry stan2.in
# 3. Sakurai-Sugiura mode: the frequencies are measured from the ground-state
#    energy, and the circle |omega - 1.2| < 1.0 replaces the frequency grid.
grep -v -e '^OmegaOrg' -e '^OmegaMax' -e '^OmegaMin' -e '^OmegaIm' -e '^NOmega' modpara.def > modpara_ss.def
cat >> modpara_ss.def <<END
OmegaOrg       ${E0}
SSCenter       1.2
SSRadius       1.0
SSNumQuad      64
SSNumMoment    16
END
sed -e 's/modpara.def/modpara_ss.def/' namelist.def > namelist_ss.def
"$1" -e namelist_ss.def
