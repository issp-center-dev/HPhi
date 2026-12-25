"""Reject spinless Ising input and stop every solver if diagonal setup fails."""

import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile

from testSpinlessCalc import generate_locspn, generate_modpara, generate_trans


hphi = Path(sys.argv[1]).resolve()
work = Path(tempfile.mkdtemp(prefix="diagonal-errors-", dir=Path.cwd()))


def run(label, mode, filename, error=None):
    proc = subprocess.run([hphi, mode, filename], stdout=subprocess.PIPE,
                          stderr=subprocess.STDOUT, text=True, timeout=30)
    (Path.cwd() / f"{label}.log").write_text(proc.stdout)
    if error is None:
        passed = proc.returncode == 0
    else:
        solver_markers = ("Eigenvalue with LOBPCG", "Start: Calculating a spectrum.",
                          "Start: Calculate tridiagonal matrix components.")
        passed = (proc.returncode != 0 and error in proc.stdout
                  and not any(marker in proc.stdout for marker in solver_markers))
    if not passed:
        raise RuntimeError(f"{label} returned {proc.returncode}\n{proc.stdout}")


def write_rows(filename, header, rows):
    Path(filename).write_text(f"=====\n{header} {len(rows)}\n=====\n=====\n=====\n"
                              + "\n".join(rows) + "\n")


# Four sites with unit hopping and 0.7 n_i n_j around the ring (issue #316).
os.chdir(work)
generate_locspn(4)
generate_trans(4)
write_rows("interall.def", "NInterAll",
           [f"{i} 0 {i} 0 {j} 0 {j} 0 0.7 0" for i, j in ((0, 1), (1, 2), (2, 3), (3, 0))])
write_rows("ising.def", "NIsing", ["0 1 0.5"])
names = "ModPara modpara.def\nCalcMod calcmod.def\nLocSpin locspn.def\nTrans trans.def\nInterAll interall.def\n"
Path("valid.def").write_text(names)
Path("invalid.def").write_text(names + "Ising ising.def\n")
for model, number, energy in (("SpinlessFermion", 7, (0.7 - math.sqrt(0.7**2 + 16)) / 2),
                              ("SpinlessFermionGC", 8, -2.0)):
    generate_modpara(4, 2, model)
    Path("calcmod.def").write_text(f"CalcType 3\nCalcModel {number}\n")
    run(f"ising-{number}", "-e", "invalid.def", "Ising is not active in SpinlessFermion")
    run(f"control-{number}", "-e", "valid.def")
    (row,) = [line.split() for line in Path("output/zvo_energy.dat").read_text().splitlines()
              if line.split()[:1] == ["Energy"]]
    if not math.isclose(float(row[1]), energy, rel_tol=0, abs_tol=1e-9):
        raise RuntimeError(f"{model}: expected {energy}, got {row[1]}")

# Valid Hubbard input reaches diagonalcalc independently of the spinless guard.
# A directory at the diagnostic file path makes fopen fail even as root.
hubbard = work / "hubbard"
hubbard.mkdir()
os.chdir(hubbard)
Path("stan.in").write_text('model="Hubbard"\nmethod="CG"\nlattice="chain"\nL=4\n'
                           't=1\nU=4\nnelec=4\n2Sz=0\nEigenVecIO="out"\n')
run("ground-state", "-s", "stan.in")
checkfile = Path("output/CHECK_CoulombIntra.dat")
checkfile.rename("ground-state-check.dat")
checkfile.mkdir()
error = "FileOpenError: ./output/CHECK_CoulombIntra.dat"
run("ground-state-error", "-e", "namelist.def", error)

write_rows("single.def", "NSingleExcitation", ["1 0 0 1.0 0.0"])
write_rows("single_ex_bra_1.def", "NSingleExcitation", ["0 0 0 1.0 0.0"])
names = ("ModPara spectrum-params.def\nCalcMod spectrum-mode.def\nLocSpin locspn.def\n"
         "Trans trans.def\nCoulombIntra coulombintra.def\nSingleExcitation single.def\n")
params = Path("modpara.def").read_text() + "\nNOmega 3\nOmegaMin -4 0.2\nOmegaMax 4 0.2\n"
for case, calc_spec in (("normal", 1), ("restart", 2), ("multi-bra", 1)):
    if case == "multi-bra":
        extra = "SingleExcitationBra single.def\nSpectrumVec zvo_eigenvec\n"
        loop = "SpectrumLoopExct 1\nSpectrumNumBra 2\n"
    else:
        extra = "SpectrumVec zvo_eigenvec_0\n"
        loop = ""
    Path("spectrum.def").write_text(names + extra)
    Path("spectrum-params.def").write_text(params + loop)
    Path("spectrum-mode.def").write_text(f"CalcType 3\nCalcModel 0\nCalcSpec {calc_spec}\n")
    run(f"spectrum-{case}", "-e", "spectrum.def", error)
