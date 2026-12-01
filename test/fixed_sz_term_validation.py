"""Read fixed-Sz Expert inputs and check the same operators in allowed sectors."""

import math
from pathlib import Path
import subprocess
import sys
import tempfile


hphi = Path(sys.argv[1]).resolve()
root = Path(tempfile.mkdtemp(prefix="fixed-sz-terms-", dir=Path.cwd()))


def definition(path, header, count, rows):
    path.write_text(f"=====\n{header} {count}\n=====\n=====\n=====\n"
                    + "".join(" ".join(map(str, row)) + "\n" for row in rows))


def hermitian_pair(*operators, amplitude=0.3):
    return [tuple(index for op in order for index in op) + (amplitude, 0)
            for order in (operators, operators[::-1])]


def check(name, model, sector, spins, keyword, rows, energy=None, diagnostic=None):
    path = root / name
    path.mkdir()
    (path / "calcmod.def").write_text(f"CalcType 3\nCalcModel {model}\n")
    (path / "modpara.def").write_text(
        "=====\nModel_Parameters 0\n=====\nHPhi_Cal_Parameters\n=====\n"
        f"CDataFileHead zvo\nCParaFileHead zqp\n=====\nNsite {len(spins)}\n{sector}"
        "Lanczos_max 200\nLanczosEps 12\nexct 1\ninitial_iv -1\n")
    definition(path / "locspn.def", "NlocalSpin", sum(s > 0 for s in spins), enumerate(spins))
    definition(path / "interaction.def", "N" + keyword, len(rows), rows)
    (path / "namelist.def").write_text("CalcMod calcmod.def\nModPara modpara.def\n"
                                      f"LocSpin locspn.def\n{keyword} interaction.def\n")
    proc = subprocess.run([hphi, "-e", "namelist.def"], cwd=path, text=True,
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=30)
    (path / "run.log").write_text(proc.stdout)
    output = path / "output/zvo_energy.dat"
    if energy is None:
        if diagnostic is None:
            diagnostic = f"{keyword} term does not conserve total Sz"
        if proc.returncode == 0 or diagnostic not in proc.stdout or output.exists():
            raise RuntimeError(f"{name}: expected input rejection\n{proc.stdout}")
    else:
        if proc.returncode:
            raise RuntimeError(f"{name}: exit {proc.returncode}\n{proc.stdout}")
        (value,) = [float(line.split()[1]) for line in output.read_text().splitlines()
                    if line.split()[:1] == ["Energy"]]
        if not math.isclose(value, energy, rel_tol=0, abs_tol=1e-9):
            raise RuntimeError(f"{name}: expected {energy}, got {value}")


# The exchange flips opposite spins and has eigenvalues ±0.3 in its two-state
# block. Flipping both spins in the same direction requires SpinGC.
for twice_s in (1, 2):
    spins = (twice_s, twice_s)
    double_flip = ((0, twice_s), (0, 0), (1, twice_s), (1, 0))
    flip = hermitian_pair(*double_flip)
    exchange = hermitian_pair((0, twice_s), (0, 0), (1, 0), (1, twice_s))
    check(f"spin-{twice_s}-fixed", 1, "2Sz 0\n", spins, "InterAll", flip)
    check(f"spin-{twice_s}-gc", 4, "", spins, "InterAll", flip, -0.3)
    cancelled = flip + hermitian_pair(*double_flip, amplitude=-0.3)
    check(f"spin-{twice_s}-exchange", 1, "2Sz 0\n", spins, "InterAll", cancelled + exchange, -0.3)

# With spin 1, opposite changes of unequal magnitude still leave the sector.
unequal = hermitian_pair((0, 2), (0, 0), (1, 0), (1, 1))
check("spin-unequal-changes", 1, "2Sz 0\n", (2, 2), "InterAll", unequal)

# For spin 1/2 the same-site square vanishes; fixed-Sz input rejects its
# indices. The same-site product S+ S- is a valid projector.
square = hermitian_pair((0, 0), (0, 1), (0, 0), (0, 1))
check("spin-half-same-site-square", 1, "2Sz 0\n", (1, 1), "InterAll", square)
projector = (0, 0, 0, 1, 0, 1, 0, 0, -0.3, 0)
check("spin-half-same-site-projector", 1, "2Sz 0\n", (1, 1), "InterAll", [projector], -0.3)

local_flip = hermitian_pair((0, 1), (0, 0))
check("spin-trans-fixed", 1, "2Sz 0\n", (1, 1), "Trans", local_flip)
check("spin-trans-gc", 4, "", (1, 1), "Trans", local_flip, -0.3)

# Only spin indices 0, 1 and 2 exist on a spin-1 site. Validate the
# original indices even when the coefficients of a spin flip sum to zero.
for spin, energy in ((2, -0.3), (3, None)):
    operators = ((0, spin), (0, 0))
    cancelled = hermitian_pair(*operators) + hermitian_pair(*operators, amplitude=-0.3)
    diagonal = (0, 1, 0, 1, 0.3, 0)
    check(f"spin-one-cancelled-index-{spin}", 1, "2Sz 0\n", (2, 2), "Trans",
          cancelled + [diagonal], energy, diagnostic="Spin index is incorrect for transfers")

# One itinerant fermion. A Kondo site also carries one localized spin.
# Outside fixed Sz, flipping either spin gives a lowest eigenvalue of -0.3.
for model, gc_model, spins, sz in ((0, 3, (0, 0), 1), (9, 10, (0, 0), 1), (2, 5, (1, 0), 0)):
    fixed = f"Ncond 1\n2Sz {sz}\n"
    for site in ((0, 1) if model == 2 else (0,)):
        flip = hermitian_pair((site, 1), (site, 0))
        check(f"trans-{model}-{site}-fixed", model, fixed, spins, "Trans", flip)
        check(f"trans-{model}-{site}-n", model, "Ncond 1\n", spins, "Trans", flip, -0.3)
        check(f"trans-{model}-{site}-gc", gc_model, "", spins, "Trans", flip, -0.3)
    cancelled = local_flip + hermitian_pair((0, 1), (0, 0), amplitude=-0.3)
    diagonal = (1, 0, 1, 0, 0.3, 0)
    check(f"trans-{model}-diagonal", model, fixed, spins, "Trans", cancelled + [diagonal], -0.3)

# Legacy Nup/Ndown also selects a fixed sector without an explicit 2Sz.
check("hubbard-nup-ndown", 0, "Nup 1\nNdown 0\n", (0, 0), "Trans", local_flip)
imaginary_flip = [(0, 1, 0, 0, 0, 0.3), (0, 0, 0, 1, 0, -0.3)]
check("hubbard-imaginary-flip", 0, "Ncond 1\n2Sz 1\n", (0, 0), "Trans", imaginary_flip)
