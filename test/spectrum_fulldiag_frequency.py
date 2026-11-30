"""Check single-state FullDiag spectra and the Expert-mode frequency range."""
from pathlib import Path
import subprocess
import sys
import tempfile


hphi = Path(sys.argv[1]).resolve()
root = Path(tempfile.mkdtemp(prefix="fulldiag-spectrum-", dir=Path.cwd()))


def run(path, mode, infile, label, success=True):
    proc = subprocess.run([str(hphi), mode, infile], cwd=path, stdout=subprocess.PIPE,
                          stderr=subprocess.STDOUT, text=True, timeout=30)
    (path / f"{label}.log").write_text(proc.stdout)
    assert (proc.returncode == 0) == success, proc.stdout
    return proc.stdout


def check(path, frequencies, grid_imag, weight):
    rows = (path / "output/zvo_DynamicalGreen.dat").read_text().splitlines()
    assert len(rows) == len(frequencies), rows
    for row, omega in zip(rows, frequencies):
        x, y, re, im = map(float, row.split())
        assert abs(complex(x, y) - complex(omega, grid_imag)) < 1e-9, row
        # Each of these spin correlations has one pole at excitation energy 1.
        assert abs(complex(re, im) - weight / complex(omega - 1, 0.1)) < 1e-9, row


dimer = root / "expert"
dimer.mkdir()
mod = ("=====\nModel_Parameters 0\n=====\n=====\n=====\n"
       "CDataFileHead zvo\nCParaFileHead zqp\n=====\nNsite 2\n"
       "Lanczos_max 100\nLanczosEps 14\nexct 1\n")
names = "CalcMod calc.def\nModPara mod.def\nLocSpin loc.def\nInterAll bond.def\n"
calc = "CalcType 2\nCalcModel 4\nSolver 0\n"
(dimer / "loc.def").write_text("=====\nNlocalSpin 2\n=====\n=====\n=====\n0 1\n1 1\n")
(dimer / "bond.def").write_text(
    "=====\nNInterAll 6\n=====\n=====\n=====\n"
    "0 0 0 1 1 1 1 0 0.5 0\n1 0 1 1 0 1 0 0 0.5 0\n"
    "0 0 0 0 1 0 1 0 0.25 0\n0 0 0 0 1 1 1 1 -0.25 0\n"
    "0 1 0 1 1 0 1 0 -0.25 0\n0 1 0 1 1 1 1 1 0.25 0\n")
(dimer / "namelist.def").write_text(names)
(dimer / "mod.def").write_text(mod)
(dimer / "calc.def").write_text(calc + "OutputEigenVec 1\n")
run(dimer, "-e", "namelist.def", "ground")
(dimer / "calc.def").write_text(calc + "CalcSpec 1\n")
(dimer / "sz.def").write_text("=====\nNPairExcitation 2\n=====\n=====\n=====\n"
                              "0 0 0 0 1 -0.5 0\n0 1 0 1 1 0.5 0\n")
(dimer / "namelist.def").write_text(names + "SpectrumVec zvo_eigenvec_0\nPairExcitation sz.def\n")
mod += "NOmega 4\nOmegaOrg -0.75 0.1\n"
(dimer / "mod.def").write_text(mod + "OmegaMin 0\nOmegaMax 2\n")
run(dimer, "-e", "namelist.def", "spectrum")
check(dimer, [0, 0.5, 1, 1.5], 0, 0.25)

# A Lanczos history from an earlier run must not decide a FullDiag spectrum's grid.
(dimer / "output/zvo_Lanczos_Step.dat").write_text(
    "Lanczos steps\nenergies\nstp=4 -0.75 0.25 0.25 0.25 1.5\n")
for label, bounds in (("neither", ""), ("lower", "OmegaMin 0\n"), ("upper", "OmegaMax 2\n")):
    (dimer / "mod.def").write_text(mod + bounds)
    log = run(dimer, "-e", "namelist.def", label, success=False)
    assert "FullDiag spectra require both OmegaMin and OmegaMax in ModPara" in log, log

chain = root / "standard"
chain.mkdir()
common = 'model = Spin\nmethod = FullDiag\nlattice = chain\nL = 4\n2Sz = 0\nJ = 1\n'
(chain / "ground.in").write_text(common + 'EigenVecIO = "out"\n')
(chain / "spectrum.in").write_text(
    common + 'CalcSpec = "Normal"\nSpectrumType = "SzSz"\nSpectrumQL = 0.5\n'
    "NOmega = 8\nOmegaOrg = -2\nOmegaIm = 0.1\n")
run(chain, "-s", "ground.in", "ground")
run(chain, "-s", "spectrum.in", "spectrum")
check(chain, [-9 + n * 2.25 for n in range(8)], 0.1, 8 / 3)
