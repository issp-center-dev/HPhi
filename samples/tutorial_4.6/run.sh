#!/bin/sh
set -e
# 1. ground state (its vector is written to output/zvo_eigenvec_0_rank_0.dat)
"$1" -s stan1.in
# 2. input files of a spectrum calculation (standard mode, dry run); the
#    excitation operator made here is replaced by the ones below
"$1" -sdry stan2.in
# 3. four operators S^z_i (i = 0, 1, 2, 3), as kets and as bras:
#    G_ij(z) = <0| S^z_i (z - H)^{-1} S^z_j |0>.
#    Set 0 is named in the namelist, the sets 1.. are pair_ex_<op>.def and
#    pair_ex_bra_<b>.def in the working directory.
for i in 0 1 2 3; do
  for name in pair_ex_${i}.def pair_ex_bra_${i}.def; do
    cat > ${name} <<END
=============================================
NPairExcitation 2
=============================================
======== S^z at site ${i} ===================
=============================================
${i} 0 ${i} 0 1  0.5 0.0
${i} 1 ${i} 1 1 -0.5 0.0
END
  done
done
grep -v -e 'Excitation' -e 'SpectrumVec' namelist.def > namelist_base.def
cat >> namelist_base.def <<END
PairExcitation pair_ex_0.def
PairExcitationBra pair_ex_bra_0.def
SpectrumVec zvo_eigenvec
END
# The frequencies are measured from the energy of the eigenstate:
# 120 points omega = -1, -0.95, ..., 4.95 (-1 <= omega < 5) with the
# Lorentzian width eta = 0.1.
grep -v -e '^OmegaOrg' -e '^OmegaMax' -e '^OmegaMin' -e '^OmegaIm' -e '^NOmega' \
     -e '^Spectrum' modpara.def > modpara_one.def
cat >> modpara_one.def <<END
OmegaMin       -1.0
OmegaMax       5.0
NOmega         120
OmegaIm        0.1
SpectrumLoopExct 1
SpectrumNumOp  4
SpectrumNumBra 4
END
# 4. reference: one shifted BiCG solve for each operator (4 solves); the
#    standard output of the solver goes to output/std_one.out
sed -e 's/modpara.def/modpara_one.def/' namelist_base.def > namelist_one.def
"$1" -e namelist_one.def > output/std_one.out
mkdir -p output/one
cp output/zvo_DynamicalGreen_0_?_?.dat output/one/
# 5. the same with one shifted block BiCG solve for the four operators
#    (standard output: output/std_block.out)
cat modpara_one.def > modpara_block.def
echo "SpectrumBlock  1" >> modpara_block.def
sed -e 's/modpara.def/modpara_block.def/' namelist_base.def > namelist_block.def
"$1" -e namelist_block.def > output/std_block.out
# 6. compare the 16 files and the numbers of the products with the Hamiltonian
for f in output/one/zvo_DynamicalGreen_0_?_?.dat; do
  paste ${f} output/$(basename ${f})
done | awk '
  { dr = $3 - $7; di = $4 - $8; d = sqrt(dr * dr + di * di); if (d > m) m = d }
  END { printf "Maximum difference between one-by-one and block: %.1e\n", m }'
awk '/BiCG residual summary: last_iter=/ { sub(/.*last_iter=/, ""); n += 2 * $1 }
  END { printf "Products with the Hamiltonian, one by one: %d\n", n }' output/std_one.out
awk '$1 !~ /^#/ { printf "Products with the Hamiltonian, block     : %d (%d iterations of a block of %d)\n", $8 + $9, $6, $3 }' \
  output/zvo_SpectrumBlock.dat
