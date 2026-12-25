"""The total spin-up number is 2 on every vector in this sector."""
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np

import restart_common as rc

TOOL = Path(__file__).resolve().parents[1] / "tool" / "finite_T_spectrum.py"


def prepare(folder, count):
    (folder / "HPhi").symlink_to(rc.hphi())
    rc.generate(folder, "model=Hubbard\nmethod=CG\nlattice=chain\nL=4\nt=0.01\nU=0.04\n"
                f"nelec=4\n2Sz=0\nexct={count}\nEigenVecIO=out\noutputmode=none\n")
    rc.run(folder, "ground", mpi=False)
    (folder / "pair.def").write_text("=====\nNPair 4\n=====\n=====\n=====\n" +
                                     "".join(f"{i} 0 {i} 0 1 1.0 0.0\n" for i in range(4)))
    # Use the ModPara file from the namelist, including a nonzero imaginary shift.
    (folder / "modpara.def").rename(folder / "freq.def")
    names = folder / "namelist.def"
    names.write_text(names.read_text().replace("modpara.def", "freq.def"))
    rc.set_key(folder, "freq.def", "NOmega", 5)
    rc.set_key(folder, "freq.def", "OmegaMin", "0 0.05")
    rc.set_key(folder, "freq.def", "OmegaMax", "0.5 0.05")
    rc.set_key(folder, "freq.def", "OmegaOrg", "-1.2 0.025")


def check_response(path):
    rows = np.loadtxt(path, ndmin=2)
    z = 0.1 * np.arange(5) + 0.05j
    np.testing.assert_allclose(rows[:, 0] + 1j*rows[:, 1], z, atol=1e-10, rtol=0)
    np.testing.assert_allclose(rows[:, 2] + 1j*rows[:, 3], 4/(z + 0.025j), atol=1e-8, rtol=0)


def run_tool(folder, failure=None):
    result = subprocess.run([sys.executable, str(TOOL)], cwd=folder, text=True,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if failure is None:
        assert result.returncode == 0, result.stdout
    else:
        assert result.returncode and failure in result.stdout, result.stdout


for count in (20, 24):
    with tempfile.TemporaryDirectory(dir=".") as tmp:
        root = Path(tmp)
        prepare(root, count)
        inputs = {p: p.read_bytes() for p in root.glob("*.def")}
        run_tool(root)
        for p, data in inputs.items():
            assert p.read_bytes() == data, p
        output = root / "output"
        for idx in range(20):
            check_response(output / f"zvo_DynamicalGreen_{idx}.dat")
        check_response(output / "zvo_Dynamical_Green_T_0.05.dat")
        assert not (output / "zvo_DynamicalGreen_20.dat").exists()

        if count == 24:
            # A successful return without new spectra must not reuse the previous ones.
            (root / "HPhi").unlink()
            (root / "HPhi").write_text("#!/bin/sh\nexit 0\n")
            (root / "HPhi").chmod(0o755)
            error = "zvo_DynamicalGreen_0.dat"
        else:
            (output / "zvo_eigenvec_0_rank_0.dat").unlink()
            error = "zvo_eigenvec_0_rank_0.dat"
        indexed = output / "zvo_DynamicalGreen_0.dat"
        indexed.write_text("0 0.05 123 0\n" * 5)
        previous = {p: p.read_bytes() for p in output.glob("zvo_Dynamical*.dat")}
        run_tool(root, failure=error)
        assert {p: p.read_bytes() for p in output.glob("zvo_Dynamical*.dat")} == previous

        if count == 24:
            (root / "HPhi").write_text(
                '#!/bin/sh\ncd "$(dirname "$2")" || exit 1\n'
                'echo "0 0.05 1 0" > zvo_DynamicalGreen_0.dat\n'
                'echo "1 0.05 1 0" > zvo_DynamicalGreen_1.dat\n')
            run_tool(root, failure="Inconsistent frequency grid")
            (output / "zvo_energy.dat").write_text("State 0\nEnergy -1\n")
            run_tool(root, failure="Expected 20 energies, found 1")
            assert {p: p.read_bytes() for p in output.glob("zvo_Dynamical*.dat")} == previous
