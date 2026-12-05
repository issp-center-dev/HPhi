"""Run the InterAll inputs printed in both manuals and check the dimer spectrum."""
from itertools import product
import math
from pathlib import Path
import subprocess
import sys
import tempfile
from textwrap import dedent


hphi, docs = (Path(arg).resolve() for arg in sys.argv[1:])
root = Path(tempfile.mkdtemp(prefix="interall-manual-", dir=Path.cwd()))


def published_input(language):
    folder = docs / language / "source" / "filespecification" / f"expertmode_{language}"
    lines = (folder / f"InterAll_file_{language}.rst").read_text().splitlines()
    count = next(i for i, line in enumerate(lines) if line.split()[:1] == ["NInterAll"])
    end = next(i for i in range(count + 1, len(lines)) if not lines[i].strip())
    block = dedent("\n".join(lines[count - 1:end])).splitlines()
    assert int(block[1].split()[1]) == len(block[5:]) == 18, language
    return block


def check(language, sites, block):
    path = root / f"{language}-{sites}"
    path.mkdir()
    (path / "interall.def").write_text("\n".join(block) + "\n")
    (path / "calcmod.def").write_text("CalcType 2\nCalcModel 4\n")
    (path / "modpara.def").write_text(
        "=====\nModel_Parameters 0\n=====\nHPhi_Cal_Parameters\n=====\n"
        f"CDataFileHead zvo\nCParaFileHead zqp\n=====\nNsite {sites}\n"
        "Lanczos_max 64\nLanczosEps 14\nexct 1\n")
    (path / "locspn.def").write_text(f"=====\nNlocalSpin {sites}\n=====\n=====\n=====\n"
                                    + "".join(f"{i} 1\n" for i in range(sites)))
    (path / "namelist.def").write_text("CalcMod calcmod.def\nModPara modpara.def\n"
                                      "LocSpin locspn.def\nInterAll interall.def\n")
    run = subprocess.run([str(hphi), "-e", "namelist.def"], cwd=path, timeout=30,
                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    (path / "run.log").write_text(run.stdout)
    assert run.returncode == 0, run.stdout
    spectrum = sorted(float(row.split()[1])
                      for row in (path / "output/Eigenvalue.dat").read_text().splitlines())
    # Independent bonds have one singlet (-3/4) and three triplets (+1/4) each.
    expected = sorted(map(sum, product((-0.75, 0.25, 0.25, 0.25), repeat=sites // 2)))
    assert len(spectrum) == len(expected), (path, len(spectrum), len(expected))
    assert all(math.isclose(a, b, rel_tol=0, abs_tol=1e-10)
               for a, b in zip(spectrum, expected)), (path, spectrum)


for language in ("en", "ja"):
    block = published_input(language)
    check(language, 6, block)
    dimer = block[:11]
    dimer[1] = "NInterAll 6"
    check(language, 2, dimer)
