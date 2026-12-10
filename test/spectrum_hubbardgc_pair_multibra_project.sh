#!/bin/sh -e

# Pair-excitation spectra in HubbardGC: several kets and bras in one finite-temperature run
# (SpectrumNumOp, SpectrumNumBra) and the projected spectrum (SpectrumProjectWindow).
# See compare_hubbardgc_pair_multibra.py.

mkdir -p spectrum_hubbardgc_pair_multibra_project/
cd spectrum_hubbardgc_pair_multibra_project

python3 "$1/test/compare_hubbardgc_pair_multibra.py" ../../src/HPhi "${MPIRUNFC}"
