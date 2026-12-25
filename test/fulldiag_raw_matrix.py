"""Raw FullDiag matrix round trips, observables, spectra and collective read errors."""
import argparse
import os
from pathlib import Path
import shlex
import subprocess
import tempfile


BANNER = "%%MatrixMarket matrix coordinate complex hermitian\n"
NAMES = "CalcMod calc.def\nModPara mod.def\nLocSpin loc.def\nInterAll bond.def\n"
MOD = ("====\nModel_Parameters 0\n====\n====\n====\nCDataFileHead zvo\n"
       "CParaFileHead zqp\n====\nNsite 2\n2Sz 0\nLanczos_max 100\nLanczosEps 14\nexct 1\n")
GRID = "NOmega 4\nOmegaMin 0 .125\nOmegaMax 1 .125\nOmegaOrg 0 0\n"


def definition(keyword, rows):
    return f"====\n{keyword} {len(rows)}\n====\n====\n====\n" + "\n".join(rows) + "\n"


def dimer(folder, coupling=1):
    folder.mkdir()
    (folder / "output").mkdir()
    (folder / "names.def").write_text(NAMES)
    (folder / "mod.def").write_text(MOD)
    (folder / "loc.def").write_text(definition("NlocalSpin", ["0 1", "1 1"]))
    (folder / "bond.def").write_text(definition("NInterAll", [
        f"0 0 0 1 1 1 1 0 {coupling.real:.17g} {coupling.imag:.17g}",
        f"1 0 1 1 0 1 0 0 {coupling.real:.17g} {-coupling.imag:.17g}",
    ]))
    return folder / "output/zvo_Ham.dat"


def read_levels(folder):
    return [float(line.split()[1]) for line in (folder / "output/Eigenvalue.dat").read_text().splitlines()]


def close_values(actual, expected, tol):
    assert len(actual) == len(expected), (actual, expected)
    for a, e in zip(actual, expected):
        assert abs(a - e) <= tol, (a, e, tol)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("hphi", type=Path)
    parser.add_argument("--scalapack", action="store_true")
    args = parser.parse_args()
    hphi = args.hphi.resolve()
    launcher = shlex.split(os.environ["MPIRUN"]) if args.scalapack else []
    solver = int(args.scalapack)
    root = Path(tempfile.mkdtemp(prefix="raw-matrix-", dir=Path.cwd()))

    def run(folder, options, expected_error=None, mode=0):
        (folder / "calc.def").write_text(f"CalcType 2\nCalcModel 1\nSolver {solver}\nExpecMode {mode}\n" + options)
        proc = subprocess.run([*launcher, str(hphi), "-e", "names.def"], cwd=folder,
                              stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=30)
        if expected_error is None:
            assert proc.returncode == 0, f"{folder}\n{proc.stdout}"
        else:
            assert proc.returncode != 0 and expected_error in proc.stdout, f"{folder}\n{proc.stdout}"

    for i, coupling in enumerate([1 + 0j, 0.12345678901234566 + 2.5e-7j, 2.5e-7 + 0j, 5e-14j]):
        folder = root / f"precision-{i}"
        matrix = dimer(folder, coupling)
        run(folder, "")
        direct = read_levels(folder)
        close_values(direct, [-abs(coupling), abs(coupling)], 5.1e-11)
        run(folder, "OutputHam 1\n")
        lines = matrix.read_text().splitlines()
        assert len(lines) == 3 and lines[1].split() == ["2", "2", "1"], lines
        row, col, re, im = lines[2].split()
        assert (row, col) == ("2", "1") and complex(float(re), float(im)) == coupling, lines
        run(folder, "InputHam 1\n")
        close_values(read_levels(folder), direct, 0)

    # The input defines a complex Hermitian dimer with levels -1.5 and +0.5.
    # The internal model instead has real exchange and levels -1 and +1.
    folder = root / "import"
    matrix = dimer(folder)
    matrix.write_text(BANNER + "% energy shift and complex exchange\n2 2 3\n"
                      "2 2 -0.5 0\n1 1 -0.5 0\n2 1 0 1\n")
    for mode in ([0, 1, 2] if args.scalapack else [0]):
        run(folder, "InputHam 1\nOutputEigenVec 1\n", mode=mode)
        close_values(read_levels(folder), [-1.5, 0.5], 1e-10)
        phys_file, = (folder / "output").glob("zvo_phys*.dat")
        phys = [float(line.split()[0]) for line in phys_file.read_text().splitlines()[1:]]
        close_values(phys, [-1.5, 0.5], 1e-6)

    if not args.scalapack:
        (folder / "names.def").write_text(NAMES + "SpectrumVec zvo_eigenvec_0\nPairExcitation op.def\n")
        (folder / "mod.def").write_text(MOD + GRID)
        for ops, weight, pole in [
            (["0 0 0 0 1 -0.5 0", "0 1 0 1 1 0.5 0"], 0.25, 0.5),
            (["0 1 0 0 1 1 0"], 0.5, 2.0),
        ]:
            if len(ops) == 1:  # Spin raising reaches the one-dimensional polarized sector.
                matrix.write_text(BANNER + "1 1 1\n1 1 2 0\n")
            (folder / "op.def").write_text(definition("NPair", ops))
            run(folder, "InputHam 1\nCalcSpec 1\n")
            spectrum = folder / "output/zvo_DynamicalGreen.dat"
            rows = [list(map(float, line.split())) for line in spectrum.read_text().splitlines()]
            assert len(rows) == 4
            for k, (x, y, re, im) in enumerate(rows):
                z = complex(k / 4, 0.125)
                close_values([complex(x, y), complex(re, im)], [z, weight / (z - pole)], 1e-9)
        spectrum.unlink()
        matrix.write_text(BANNER + "2 2 0\n")  # Original-sector dimension supplied to S+.
        run(folder, "InputHam 1\nCalcSpec 1\n", "does not match dimension")
        assert not spectrum.exists()
        matrix.unlink()
        (folder / "op.def").write_text(definition("NPair", ["0 0 0 0 1 0 0"]))
        run(folder, "InputHam 1\nCalcSpec 1\n", "could not open Hamiltonian input")
        assert not spectrum.exists()

        # A Lehmann calculation has no Krylov recurrence to read or save.
        matrix.write_text(BANNER + "2 2 3\n2 2 -0.5 0\n1 1 -0.5 0\n2 1 0 1\n")
        (folder / "op.def").write_text(definition("NPair", ["0 1 0 1 1 0.5 0"]))
        for source in ("", "InputHam 1\n"):
            for restart in (2, 3, 4, 5):
                run(folder, f"{source}CalcSpec {restart}\n", "FullDiag spectra require CalcSpec=1")
                assert not spectrum.exists()

    # Old six-decimal files, including upper-triangle input and an empty matrix.
    folder = root / "legacy"
    matrix = dimer(folder)
    matrix.write_text("%%%%MatrixMarket MATRIX coordinate complex hermitian\n2 2 1\n"
                      "1 2 0.300000 0.400000\n# end\n")
    run(folder, "InputHam 1\n")
    close_values(read_levels(folder), [-0.5, 0.5], 1e-10)
    matrix.write_text(BANNER + "2 2 0\n")
    run(folder, "InputHam 1\n")
    close_values(read_levels(folder), [0, 0], 0)

    for label, content, error in [
        ("absent", None, "could not open Hamiltonian input"),
        ("truncated", BANNER + "2 2 2\n1 1 3 0\n", "fewer records than declared"),
        ("header", "%%MatrixMarket matrix array real general\n2 2\n", "first line must be"),
        ("rows", BANNER + "3 2 0\n", "does not match dimension"),
        ("columns", BANNER + "2 3 0\n", "does not match dimension"),
        ("partial-row", BANNER + "2 2 1\n2 1 3\n", "malformed record"),
        ("extra-row", BANNER + "2 2 0\n1 1 3 0\n", "unexpected content"),
    ]:
        folder = root / label
        matrix = dimer(folder)
        if content is not None:
            matrix.write_text(content)
        run(folder, "InputHam 1\n", error)
        assert not (folder / "output/Eigenvalue.dat").exists()
        assert not list((folder / "output").glob("zvo_phys*.dat"))


if __name__ == "__main__":
    main()
