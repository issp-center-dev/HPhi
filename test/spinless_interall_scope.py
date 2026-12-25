"""Check the spinless InterAll diagnostic and its two supported alternatives."""
from pathlib import Path
import math
import subprocess
import sys
import tempfile

from testSpinlessCalc import generate_locspn, generate_trans


hphi = Path(sys.argv[1]).resolve()
root = Path(tempfile.mkdtemp(prefix="spinless-interall-", dir=Path.cwd()))
pair = ["0 0 1 0 2 0 3 0 0.3 0", "3 0 2 0 1 0 0 0 0.3 0"]
diagonal = "0 0 0 0 1 0 1 0 0.35 0"
contracted = "0 0 1 0 1 0 0 0 0.7 0"


def definition(file, keyword, rows):
    file.write_text(f"=====\n{keyword} {len(rows)}\n=====\n=====\n=====\n"
                    + "\n".join(rows) + "\n")


for model, name in ((7, "SpinlessFermion"), (8, "SpinlessFermionGC")):
    for case in ("reject", "nbody", "projected"):
        path = root / f"{model}-{case}"
        path.mkdir()
        generate_locspn(4, path / "loc.def")
        generate_trans(4, filename=path / "trans.def")
        (path / "calc.def").write_text(f"CalcType 3\nCalcModel {model}\n")
        particles = "Ncond 2\n" if model == 7 else ""
        (path / "mod.def").write_text(
            "=====\nModel_Parameters 0\n=====\n=====\n=====\n"
            "CDataFileHead zvo\nCParaFileHead zqp\n=====\nNsite 4\n"
            + particles + "Lanczos_max 200\nLanczosEps 14\nexct 1\ninitial_iv -1\nPreCG 0\n")
        names = "CalcMod calc.def\nModPara mod.def\nLocSpin loc.def\nTrans trans.def\n"
        if case == "nbody":
            definition(path / "pair.def", "NNBodyInterAll", ["2 " + row for row in pair])
            names += "NBodyInterAll pair.def\n"
        else:
            rows = [diagonal, diagonal, contracted] + pair if case == "reject" else pair
            definition(path / "interactions.def", "NInterAll", rows)
            names += "InterAll interactions.def\n"
            if case == "projected":
                (path / "group.def").write_text(
                    "=====\nNQPTrans 1\n=====\n=====\n=====\n0 1 0\n"
                    + "".join(f"0 {i} {i} 1\n" for i in range(4)))
                names += "TransSym group.def\n"
        (path / "namelist.def").write_text(names)
        run = subprocess.run([str(hphi), "-e", "namelist.def"], cwd=path,
                             stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                             timeout=30)
        (path / "run.log").write_text(run.stdout)
        if case == "reject":
            assert run.returncode != 0, run.stdout
            for part in ("interactions.def, InterAll data row 4", name + " without TransSym",
                         "NBodyInterAll with N=2", pair[0]):
                assert part in run.stdout, run.stdout
        else:
            assert run.returncode == 0, run.stdout
            values = (path / "output/zvo_energy.dat").read_text().splitlines()
            energy = next(float(line.split()[1]) for line in values if line.split()[:1] == ["Energy"])
            # Four-site ring, t=1 and 0.3 (c0† c1 c2† c3 + h.c.).
            assert math.isclose(energy, -2.1556171120, abs_tol=1e-9, rel_tol=0), (path, energy)
