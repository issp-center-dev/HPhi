"""Check the dimensions and quantum numbers printed for each MPI process."""
import itertools
import math
from pathlib import Path
import re
import sys
import tempfile

from restart_common import generate, mpi_size, run


ranks = mpi_size()
if ranks not in (1, 3, 9):
    print("The three-site spin-1 fixture supports 1, 3 or 9 ranks.")
    sys.exit(77)
root = Path(tempfile.mkdtemp(prefix="spinone-summary-", dir=Path.cwd()))


def calculate(name, standard, *, mpi=True):
    path = root / name
    generate(path, standard)
    log = run(path, "cg", mpi=mpi)
    table = log.split("Process element info\n", 1)[1].split("\n\n", 1)[0].splitlines()
    assert table[0].split() == "Process Dimension Nup Ndown Nelec Total2Sz State".split()
    rows = [line.split() for line in table[1:]]
    dimension = int(re.search(r"Total dimension\s*:\s*(\d+)", log).group(1))
    energy = next(float(line.split()[1]) for line in (path / "output/zvo_energy.dat").read_text().splitlines()
                  if line.split()[:1] == ["Energy"])
    return rows, dimension, energy


chain = 'method="CG"\nlattice="chain"\nJ=1\n'
inter = {1: 0, 3: 1, 9: 2}[ranks]
local_sectors = [sum(state) for state in itertools.product((-2, 0, 2), repeat=3-inter)]
for sz in (-6, -4, -2, 0, 2, 4, 6, None):
    model = 'model="SpinGC"\n' if sz is None else f'model="Spin"\n2Sz={sz}\n'
    rows, dimension, energy = calculate(f"spin-1-{sz}", chain + model + "L=3\n2S=2\n")
    expected = []
    for rank in range(ranks):
        digits = [(rank // (3 ** k)) % 3 for k in range(inter)]
        if sz is None:
            local_dim, local_sz = len(local_sectors), "N/A"
        else:
            local_sz = sz - sum(2 * d - 2 for d in digits)
            local_dim = local_sectors.count(local_sz)
        row = [str(rank), str(local_dim), "N/A", "N/A", "N/A", str(local_sz)]
        if digits:
            row.append("".join(map(str, digits)))
        expected.append(row)
    assert rows == expected, (sz, rows, expected)
    assert dimension == sum(int(row[1]) for row in expected)
    # The Heisenberg triangle has E(S) = (S(S+1) - 6)/2 at J=1.
    spin = abs(sz or 0) // 2
    assert math.isclose(energy, (spin * (spin + 1) - 6) / 2, rel_tol=0, abs_tol=1e-9)

rows, _, _ = calculate("spin-half", chain + 'model="Spin"\nL=4\n2S=1\n2Sz=0\n', mpi=False)
assert rows == [["0", "6", "2", "2", "4", "0"]], rows
rows, _, _ = calculate("hubbard", 'model="Hubbard"\nmethod="CG"\nlattice="chain"\n'
                       'L=4\nt=1\nU=2\nnelec=2\n2Sz=0\n', mpi=False)
assert rows == [["0", "16", "1", "1", "2", "0"]], rows
