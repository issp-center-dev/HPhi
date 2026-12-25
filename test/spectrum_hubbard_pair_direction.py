"""Check directed spinful pair excitations across an MPI site boundary."""
import os
from pathlib import Path
import shlex
import subprocess
import sys
import tempfile


# Orbital 2*i+s has energy ENERGIES[2*i+s]. Orbitals 0, 3 and 6 are occupied.
ENERGIES = (-.8, .31, .43, -.62, .27, .44, -.71, .52)
SAME_SPIN = [(0, 0, 1, .6+.1j), (7, 3, 1, .3+.2j), (3, 7, 1, .9-.2j),
             (3, 7, 0, .16-.08j), (2, 6, 1, -.4+.3j), (4, 6, 1, .25+.13j)]
# c^dag_7 c_3 has sign -1. c_3 c^dag_7 has the opposite sign.
SAME_KET = {73: .6+.1j, 193: -.14-.28j, 13: .4-.3j, 25: .25+.13j}
SPIN_FLIP = [(7, 0, 1, .5-.2j), (5, 6, 1, -.31+.14j), (1, 6, 1, .26+.38j)]
FLIPPED_KET = {200: .5-.2j, 41: -.31+.14j, 11: -.26-.38j}
NUMBER_ONLY = [(0, 0, 1, .6+.1j), (4, 6, 1, .25+.13j), (6, 4, 0, .12-.06j),
               (5, 6, 1, -.31+.14j), (7, 3, 1, .5-.2j)]


def definition(path, label, rows, count=None):
    rows = list(rows)
    header = f"====\n{label} {len(rows) if count is None else count}\n====\n====\n====\n"
    path.write_text(header + "".join(" ".join(map(str, row)) + "\n" for row in rows))


def run(folder, command, calc, names):
    (folder / "calc.def").write_text(calc)
    (folder / "names.def").write_text(names)
    result = subprocess.run(command + ["-e", "names.def"], cwd=folder, text=True,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if result.returncode:
        raise RuntimeError(f"{folder.name} (exit {result.returncode})\n{result.stdout}")


def check(output, expected, words):
    parts = sorted(output.glob("zvo_excitedvec_rank_*.dat"),
                   key=lambda path: int(path.stem.rsplit("_", 1)[1]))
    values = []
    for part in parts:
        size, *rows = part.read_text().splitlines()
        assert int(size) == len(rows)
        values.extend(complex(*map(float, row.split(","))) for row in rows)
    assert len(values) == len(words), (len(values), len(words))
    anchor = max(expected, key=lambda word: abs(expected[word]))
    phase = values[words.index(anchor)] / expected[anchor]
    assert abs(abs(phase) - 1) < 2e-8, (output, phase)
    for word, value in zip(words, values):
        target = phase * expected.get(word, 0)
        assert abs(value - target) < 2e-8, (output, word, value, target)

    spectrum = (output / "zvo_DynamicalGreen.dat").read_text().splitlines()
    assert len(spectrum) == 3
    for row in spectrum:
        x, y, re, im = map(float, row.split())
        green = 0j
        for word, amplitude in expected.items():
            energy = sum(e for i, e in enumerate(ENERGIES) if word & (1 << i))
            green += abs(amplitude)**2 / (complex(x, y) - energy)
        assert abs(green - complex(re, im)) < 2e-8, (output, row, green)


def test_model(folder, command, model):
    folder.mkdir()
    kondo = model == 2
    definition(folder / "loc.def", "NlocalSpin", ((i, int(kondo and i == 0)) for i in range(4)), int(kondo))
    definition(folder / "trans.def", "NTransfer",
               ((i//2, i%2, i//2, i%2, -e, 0) for i, e in enumerate(ENERGIES)))
    (folder / "mod.def").write_text(
        "====\nModel_Parameters 0\n====\n====\n====\nCDataFileHead zvo\nCParaFileHead zqp\n====\n"
        "Nsite 4\nLanczos_max 500\nLanczosEps 20\ninitial_iv -1\nexct 1\n"
        "NOmega 3\nOmegaMin -1.4 .3\nOmegaMax 1.6 .3\nOmegaOrg 0 0\n"
        + {0: "Ncond 3\n2Sz 1\n", 3: "", 9: "Ncond 3\n", 2: "Ncond 2\n"}[model])
    names = "CalcMod calc.def\nModPara mod.def\nLocSpin loc.def\nTrans trans.def\n"
    calc = f"CalcModel {model}\nCalcType 3\n"
    run(folder, command, calc + "OutputEigenVec 1\n", names)
    cases = []
    if model in (0, 3):
        for terms, expected, n_up in ((SAME_SPIN, SAME_KET, 2), (SPIN_FLIP, FLIPPED_KET, 1)):
            words = [word for word in range(256) if model == 3 or
                     (bin(word).count("1") == 3 and bin(word & 0x55).count("1") == n_up)]
            cases.append((terms, expected, words))
    else:
        words = [word for word in range(256) if bin(word).count("1") == 3]
        expected = {73: .6+.1j, 25: .13+.19j, 41: -.31+.14j}
        if kondo:
            words = [word for word in words if (word & 3) in (1, 2)]
            expected[193] = -.5+.2j  # A conduction site may be doubly occupied.
        else:
            words = [word for word in words if not (word & (word >> 1) & 0x55)]
        cases.append((NUMBER_ONLY, expected, words))
    for terms, expected, words in cases:
        definition(folder / "pair.def", "NPairExcitation",
                   ((a//2, a%2, b//2, b%2, order, c.real, c.imag) for a, b, order, c in terms))
        run(folder, command, calc + "CalcSpec 1\nOutputExVec 1\n",
            names + "SpectrumVec zvo_eigenvec_0\nPairExcitation pair.def\n")
        check(folder / "output", expected, words)


if __name__ == "__main__":
    command = shlex.split(os.environ.get("MPIRUN", "")) + [str(Path(sys.argv[1]).resolve())]
    with tempfile.TemporaryDirectory(prefix="hubbard-pair-", dir=".") as tmp:
        for model in (0, 3, 9, 2):
            test_model(Path(tmp) / f"model{model}", command, model)
