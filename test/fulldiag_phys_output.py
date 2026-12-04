"""Check raw FullDiag filenames, observable columns and output failures."""
import argparse
from math import comb
import os
from pathlib import Path
import shlex
import subprocess
import tempfile


def definition(keyword, count, rows):
    return f"====\n{keyword} {count}\n====\n====\n====\n" + "\n".join(rows) + "\n"


def fermion_input(folder, model, solver):
    folder.mkdir()
    (folder / "output").mkdir()
    (folder / "names.def").write_text("CalcMod calc.def\nModPara mod.def\nLocSpin loc.def\nTrans trans.def\n")
    (folder / "calc.def").write_text(f"CalcType 2\nCalcModel {model}\nSolver {solver}\n")
    localized = int(model == 2)  # One localized spin at site zero for Kondo.
    sites = [f"{site} {int(site < localized)}" for site in range(4)]
    (folder / "loc.def").write_text(definition("NlocalSpin", localized, sites))
    (folder / "trans.def").write_text(definition("NTransfer", 1, ["1 0 1 0 -0.5 0"]))


def sector(folder, parameters):
    (folder / "mod.def").write_text("====\nModel_Parameters 0\n====\n====\n====\n"
                                    "CDataFileHead sector\nCParaFileHead zqp\n====\nNsite 4\n"
                                    "Lanczos_max 100\nLanczosEps 14\nexct 1\n" + parameters)


def run(command, folder, *args, error=None):
    proc = subprocess.run([*command, *args], cwd=folder, stdout=subprocess.PIPE,
                          stderr=subprocess.STDOUT, text=True, timeout=60)
    if error is None:
        assert proc.returncode == 0, proc.stdout
    else:
        assert proc.returncode != 0 and error in proc.stdout, proc.stdout
        assert "Finish Calculation." not in proc.stdout, proc.stdout


def check_sectors(root, command, solver):
    for name, model, fillings in [
        ("Hubbard", 0, range(1, 9)), ("tJ", 9, range(1, 5)), ("Kondo", 2, range(7)),
    ]:
        folder = root / name
        fermion_input(folder, model, solver)
        output = folder / "output"
        saved = {}
        for n in fillings:
            sector(folder, f"Ncond {n}\n")
            run(command, folder, "-e", "names.def")
            path = output / f"sector_phys_Ncond{n}.dat"
            rows = [list(map(float, line.split())) for line in path.read_text().splitlines()[1:]]
            dimensions = {0: comb(8, n), 9: comb(4, n) * 2**n, 2: 2 * comb(6, n)}
            assert len(rows) == dimensions[model], (name, n, len(rows), dimensions[model])
            expected_number = n + int(model == 2)
            assert all(row[1] == expected_number for row in rows), (name, n, rows)
            energies = [row[0] for row in rows]
            levels = [float(line.split()[1]) for line in (output / "Eigenvalue.dat").read_text().splitlines()]
            assert energies == sorted(energies) and len(energies) == len(levels), (name, n, energies, levels)
            assert all(abs(e - level) <= 5.1e-7 for e, level in zip(energies, levels)), (name, n, energies, levels)
            saved[path] = path.read_bytes()
        assert set(output.glob("sector_phys*.dat")) == set(saved)
        fixed_sz = int(model == 2)
        fixed = output / f"sector_phys_Nup{1 + fixed_sz}_Ndown1.dat"
        for params in (f"Ncond 2\n2Sz {fixed_sz}\n", f"Nup {1 + fixed_sz}\nNdown 1\n"):
            sector(folder, params)
            run(command, folder, "-e", "names.def")
            assert fixed.is_file()
            rows = fixed.read_text().splitlines()[1:]
            assert rows and all(float(line.split()[2]) == fixed_sz / 2 for line in rows), (name, params)
            fixed.unlink()  # Each fixed-Sz input must create the expected file.
        assert set(output.glob("sector_phys*.dat")) == set(saved)
        assert all(path.read_bytes() == content for path, content in saved.items())


def check_write_errors(root, command, solver):
    failures = ["open"]
    if Path("/dev/full").is_char_device():
        failures.append("flush")
    for name, target, option, diagnostic in [
        ("phys", "sector_phys_Nup1_Ndown1.dat", "", "could not write FullDiag observables file"),
        ("ham", "sector_Ham.dat", "OutputHam 1\n", "could not write Hamiltonian file"),
    ]:
        for case in ["regular", *failures]:
            folder = root / f"{name}-{case}"
            fermion_input(folder, 0, solver)
            sector(folder, "Ncond 2\n2Sz 0\n")
            with (folder / "calc.def").open("a") as stream:
                stream.write(option)
            file = folder / "output" / target
            error = None
            if case == "open":
                file.mkdir()
                error = "FileOpenError"
            elif case == "flush":
                file.symlink_to("/dev/full")
                error = diagnostic
            run(command, folder, "-e", "names.def", error=error)
            if case == "regular":
                assert file.is_file() and file.stat().st_size > 0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("hphi", type=Path)
    parser.add_argument("--scalapack", action="store_true")
    args = parser.parse_args()
    launcher = shlex.split(os.environ["MPIRUN"]) if args.scalapack else []
    command = [*launcher, str(args.hphi.resolve())]
    solver = int(args.scalapack)
    with tempfile.TemporaryDirectory(dir=Path.cwd(), prefix="phys-output-") as directory:
        root = Path(directory)
        check_sectors(root, command, solver)
        check_write_errors(root, command, solver)
        # The single eigenstate in the manual's fully occupied Hubbard chain.
        (root / "filled.in").write_text('model="Hubbard"\nlattice="chain"\nmethod="FullDiag"\n'
                                        f'L=4\nt=1\nU=2\nnelec=8\n2Sz=0\noutputmode="none"\nSolver={solver}\n')
        run(command, root, "-s", "filled.in")
        table = (root / "output/zvo_phys_Nup4_Ndown4.dat").read_text().splitlines()
        assert table[0].split() == ["<H>", "<N>", "<Sz>", "<S2>", "<D>"] and len(table) == 2
        assert list(map(float, table[1].split())) == [8, 8, 0, 0, 4]


if __name__ == "__main__":
    main()
