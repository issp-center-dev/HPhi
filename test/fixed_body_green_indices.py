"""Validate site and spin indices in fixed-order Expert correlation requests."""
import math
from pathlib import Path
import subprocess
import sys
import tempfile


hphi = Path(sys.argv[1]).resolve()
root = Path(tempfile.mkdtemp(prefix="fixed-body-green-", dir=Path.cwd()))
orders = {"ThreeBodyG": 3, "FourBodyG": 4, "SixBodyG": 6}


def definition(path, count, rows):
    path.write_text(f"=====\nCount {count}\n=====\n=====\n=====\n"
                    + "".join(" ".join(map(str, row)) + "\n" for row in rows))


def run(name, model, spins, requests, *, error=None, measure=False, declared=None):
    path = root / name
    path.mkdir()
    # Matrix export exercises acceptance without requiring an observable evaluator.
    calc = "CalcType 3\n" if measure else "CalcType 2\nOutputHam 1\n"
    (path / "calcmod.def").write_text(calc + f"CalcModel {model}\n")
    (path / "modpara.def").write_text(
        "=====\nModel_Parameters 0\n=====\nHPhi_Cal_Parameters\n=====\n"
        f"CDataFileHead zvo\nCParaFileHead zqp\n=====\nNsite {len(spins)}\n"
        "Lanczos_max 100\nLanczosEps 12\nexct 1\ninitial_iv -1\n")
    definition(path / "locspn.def", sum(s > 0 for s in spins), enumerate(spins))
    names = "CalcMod calcmod.def\nModPara modpara.def\nLocSpin locspn.def\n"
    if measure:
        # A field favoring spin index 1 at both sites has a unique product ground state.
        definition(path / "trans.def", 2, [(i, 1, i, 1, 1, 0) for i in range(2)])
        names += "Trans trans.def\n"
    for keyword, rows in requests.items():
        definition(path / f"{keyword}.def", len(rows) if declared is None else declared, rows)
        names += f"{keyword} {keyword}.def\n"
    (path / "namelist.def").write_text(names)
    result = subprocess.run([str(hphi), "-e", "namelist.def"], cwd=path, timeout=30,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    (path / "run.log").write_text(result.stdout)
    if error:
        keyword, reason = error
        if (result.returncode == 0 or reason not in result.stdout or
                f"Error: {keyword}.def" not in result.stdout or
                "Start: Setting Hamiltonian" in result.stdout):
            raise RuntimeError(f"{name}: expected a definition-file error for {reason}\n{result.stdout}")
    elif result.returncode != 0:
        raise RuntimeError(f"{name}: valid input failed\n{result.stdout}")
    return path / "output"


def projectors(order, spin=1):
    return [index for k in range(order) for index in (k % 2, spin, k % 2, spin)]


requests = {}
for keyword, order in orders.items():
    occupied = projectors(order)
    empty = occupied.copy()
    empty[-3] = empty[-1] = 0
    requests[keyword] = [occupied, empty]
output = run("polarized-spin", 4, (1, 1), requests, measure=True)
for keyword, rows in requests.items():
    lines = (output / f"zvo_{keyword[:-1]}_eigen0.dat").read_text().splitlines()
    assert len(lines) == len(rows), keyword
    for line, row, wanted in zip(lines, rows, (1.0, 0.0)):
        fields = line.split()
        assert list(map(int, fields[:-2])) == row
        assert math.isclose(float(fields[-2]), wanted, rel_tol=0, abs_tol=1e-9)
        assert abs(float(fields[-1])) < 1e-9

# Check every operator position, including the final annihilation operator.
for keyword, order in orders.items():
    for op in range(2 * order):
        row = projectors(order)
        field = op % 2
        row[2 * op + field] = -1 if op % 4 < 2 else 2
        reason = f"{keyword} operator {op + 1} has {'spin' if field else 'site'} index"
        run(f"{keyword}-{op}", 4, (1, 1), {keyword: [row]}, error=(keyword, reason))

# For localized spins the upper bound depends on the particular site.
mixed = [0, 1, 0, 1, 1, 2, 1, 2]
run("mixed-spins", 4, (1, 2), {"FourBodyG": [mixed * 2]})
wrong_site = mixed * 2
wrong_site[1] = 2
run("lower-spin-site", 4, (1, 2), {"FourBodyG": [wrong_site]},
    error=("FourBodyG", "spin index 2 outside [0, 1] at site 0"))

for label, model, spins, maximum in (("spinless", 8, (0, 0), 0), ("hubbard", 3, (0, 0), 1),
                                      ("kondo", 5, (1, 0), 1)):
    row = projectors(6, maximum)
    run(f"{label}-valid", model, spins, {"SixBodyG": [row]})
    row[-1] = maximum + 1
    run(f"{label}-spin", model, spins, {"SixBodyG": [row]},
        error=("SixBodyG", f"spin index {maximum + 1} outside [0, {maximum}] at site 1"))

row = projectors(6)
run("incomplete-pair", 4, (1, 1), {"SixBodyG": [row[:-1]]},
    error=("SixBodyG", "operator 12 requires integer site and spin indices"))
run("fractional-spin", 4, (1, 1), {"SixBodyG": [row[:-1] + ["1.5"]]},
    error=("SixBodyG", "operator 12 requires integer site and spin indices"))
run("missing-row", 4, (1, 1), {"SixBodyG": [row]}, declared=2,
    error=("SixBodyG", "declares 2 rows but contains 1"))
run("extra-row", 4, (1, 1), {"SixBodyG": [row]}, declared=0,
    error=("SixBodyG", "has more than 0 rows"))
