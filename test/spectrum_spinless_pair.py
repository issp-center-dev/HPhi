"""Check directed spinless pair excitations on an exactly known product state."""
import os
from pathlib import Path
import shlex
import subprocess
import sys
import tempfile


ENERGIES = (-.8, .31, .43, -.62, .27, .44, -.71, .52)
GROUND = sum(1 << site for site in (0, 3, 6))
KET = [(0, 0, 1, .5+.1j), (5, 5, 0, -.2+.2j), (2, 0, 1, .4-.3j),
       (7, 6, 1, .3+.1j), (1, 6, 1, -.2+.45j), (0, 4, 0, .17-.08j),
       (0, 7, 1, .4j), (6, 1, 0, .09-.07j)]


def excited_state(terms):
    result = {}
    for left, right, order, coefficient in terms:
        word = GROUND
        for site, create in ((right, order == 0), (left, order == 1)):
            bit = 1 << site
            if bool(word & bit) == create:
                break
            if bin(word & (bit - 1)).count("1") % 2:
                coefficient = -coefficient
            word ^= bit
        else:
            result[word] = result.get(word, 0) + coefficient
    return result


def definition(path, label, rows, count=None):
    rows = list(rows)
    header = f"====\n{label} {len(rows) if count is None else count}\n====\n====\n====\n"
    path.write_text(header + "".join(" ".join(map(str, row)) + "\n" for row in rows))


def run(command, folder, calc, names):
    (folder / "calc.def").write_text(calc)
    (folder / "names.def").write_text(names)
    result = subprocess.run(command + ["-e", "names.def"], cwd=folder, text=True,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if result.returncode:
        raise RuntimeError(f"{folder.name} (exit {result.returncode})\n{result.stdout}")


def check(command, folder, model):
    folder.mkdir()
    definition(folder / "loc.def", "NlocalSpin", ((i, 0) for i in range(8)), 0)
    definition(folder / "trans.def", "NTransfer",
               ((i, 0, i, 0, -energy, 0) for i, energy in enumerate(ENERGIES)))
    (folder / "mod.def").write_text(
        "====\nModel_Parameters 0\n====\n====\n====\nCDataFileHead zvo\nCParaFileHead zqp\n====\n"
        "Nsite 8\nLanczos_max 500\nLanczosEps 20\ninitial_iv -1\nexct 1\n"
        "NOmega 3\nOmegaMin -1.4 .3\nOmegaMax 1.6 .3\nOmegaOrg 0 0\n"
        + ("Ncond 3\n" if model == 7 else ""))
    names = "CalcMod calc.def\nModPara mod.def\nLocSpin loc.def\nTrans trans.def\n"
    calc = f"CalcModel {model}\nCalcType 3\n"
    run(command, folder, calc + "OutputEigenVec 1\n", names)

    definition(folder / "ket.def", "NPairExcitation",
               ((i, 0, j, 0, order, c.real, c.imag) for i, j, order, c in KET))
    run(command, folder, calc + "CalcSpec 1\nOutputExVec 1\n",
        names + "SpectrumVec zvo_eigenvec_0\nPairExcitation ket.def\n")

    ket = excited_state(KET)
    output = folder / "output"
    spectrum = (output / "zvo_DynamicalGreen.dat").read_text().splitlines()
    assert len(spectrum) == 3
    for row in spectrum:
        re_z, im_z, re_g, im_g = map(float, row.split())
        z = complex(re_z, im_z)
        expected = 0j
        for word, amplitude in ket.items():
            energy = sum(value for site, value in enumerate(ENERGIES) if word & (1 << site))
            expected += abs(amplitude)**2 / (z - energy)
        assert abs(complex(re_g, im_g) - expected) < 2e-8, (model, z, expected, re_g, im_g)

    words = [w for w in range(1 << 8) if model == 8 or bin(w).count("1") == 3]
    values = []
    chunks = sorted(output.glob("zvo_excitedvec_rank_*.dat"),
                    key=lambda p: int(p.stem.rsplit("_", 1)[1]))
    for part in chunks:
        size, *rows = part.read_text().splitlines()
        assert int(size) == len(rows)
        values.extend(complex(*map(float, row.split(","))) for row in rows)
    assert len(values) == len(words)
    # Eigenvectors have an arbitrary global phase. Retain all relative phases and the norm.
    phase = values[words.index(GROUND)] / ket[GROUND]
    assert abs(abs(phase) - 1) < 2e-8, (model, phase)
    error = max(abs(value - phase * ket.get(word, 0)) for word, value in zip(words, values))
    assert error < 2e-8, (model, error)


if __name__ == "__main__":
    launcher = shlex.split(os.environ.get("MPIRUN", ""))
    command = launcher + [str(Path(sys.argv[1]).resolve())]
    with tempfile.TemporaryDirectory(prefix="spinless-pair-", dir=".") as work:
        for model in (7, 8):
            check(command, Path(work) / f"model{model}", model)
