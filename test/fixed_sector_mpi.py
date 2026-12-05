"""Check local basis dimensions and spin flips against diagonal product states."""
import os
from pathlib import Path
import shlex
import struct
import sys
import tempfile

from spectrum_spinless_pair import definition, run


NAMES = "CalcMod calc.def\nModPara mod.def\nLocSpin loc.def\nTrans trans.def\n"
MOD_HEADER = ("====\nModel_Parameters 0\n====\n====\n====\n"
              "CDataFileHead zvo\nCParaFileHead zqp\n====\n")
TOL = 2e-8


def prepare(folder, fields, levels, model, sector):
    folder.mkdir()
    spin = levels - 1 if model == 1 else 0
    definition(folder / "loc.def", "NlocalSpin", ((i, spin) for i in range(len(fields))),
               len(fields) if spin else 0)
    if spin:
        transfer = ((i, s, i, s, -field * s, 0)
                    for i, field in enumerate(fields) for s in range(levels))
    else:
        transfer = ((i, 0, i, 0, -field, 0) for i, field in enumerate(fields))
    definition(folder / "trans.def", "NTransfer", transfer)
    return (
        MOD_HEADER + f"Nsite {len(fields)}\n{sector}\nLanczos_max 500\n"
        "initial_iv -1\nPreCG 0\nexct 1\nNOmega 5\nOmegaMin -2 .32\nOmegaMax 3 .32\nOmegaOrg 0 0\n")


def ground_state(folder, ranks, local_states, words, ground):
    # Raw CG vectors store a native int, unsigned long, and a dummy complex entry.
    values = {}
    for rank in range(ranks):
        part = (folder / "output" / f"zvo_eigenvec_0_rank_{rank}.dat").read_bytes()
        dim, = struct.unpack_from("@L", part, struct.calcsize("@i"))
        start = struct.calcsize("@i") + struct.calcsize("@L") + 16
        rank_words = [word for word in words if word // local_states == rank]
        assert len(part) == start + 16 * dim and dim == len(rank_words), (folder, rank, dim, rank_words)
        values.update(zip(rank_words, (complex(x, y) for x, y in struct.iter_unpack("=dd", part[start:]))))
    assert abs(abs(values[ground]) - 1) < TOL, (folder, values)
    assert all(abs(a) < TOL for word, a in values.items() if word != ground), (folder, values)
    return values[ground]


def check_basis(root, command, ranks):
    sites = max(3, ranks.bit_length())  # One local site for four or more MPI ranks.
    fields = [i + .25 for i in range(sites)]
    for model, settings in ((1, (0, 1, -1)), (7, (0, 1))):
        for particles in (1, sites - 1):
            words = [w for w in range(1 << sites) if bin(w).count("1") == particles]
            ground = (1 << particles) - 1
            sector = f"2Sz {2 * particles - sites}" if model == 1 else f"Ncond {particles}"
            for hs in settings:
                folder = root / f"model{model}-n{particles}-hs{hs}"
                mod = prepare(folder, fields, 2, model, sector + f"\nCalcHS {hs}")
                (folder / "mod.def").write_text(mod + "LanczosEps 20\n")
                run(command, folder, f"CalcType 3\nCalcModel {model}\nOutputEigenVec 1\n", NAMES)
                ground_state(folder, ranks, (1 << sites) // ranks, words, ground)
                energy = next(float(s.split()[1]) for s in
                              (folder / "output/zvo_energy.dat").read_text().splitlines()
                              if s.split()[:1] == ["Energy"])
                assert abs(energy - sum(fields[:particles])) < TOL, (folder, energy)


def check_flips(root, command, ranks, levels):
    sites = 8 if levels == 2 else 5
    if ranks >= levels ** sites:
        print(f"The {sites}-site fixture requires at least one local site.")
        sys.exit(77)
    local_states = levels ** sites // ranks
    coefficient = .71 - .37j
    for direction in (1, -1):
        # One defect at the last site. Flipping it reaches the unique saturated state.
        fields = [direction * (i + 1) / 10 for i in range(sites)]
        digit = levels - 1 if direction == 1 else 0
        target = levels ** sites - 1 if direction == 1 else 0
        words = sorted(target - direction * levels ** i for i in range(sites))
        ground = target - direction * levels ** (sites - 1)
        folder = root / f"levels{levels}-step{direction}"
        sz = 2 * (sites * digit - direction) - sites * (levels - 1)
        mod = prepare(folder, fields, levels, 1, f"2Sz {sz}")
        (folder / "mod.def").write_text(mod + "LanczosEps 20\n")
        calc = "CalcType 3\nCalcModel 1\n"
        run(command, folder, calc + "OutputEigenVec 1\n", NAMES)
        phase = ground_state(folder, ranks, local_states, words, ground)
        last = sites - 1
        definition(folder / "pair.def", "NPairExcitation",
                   [(last, digit, last, digit - direction, 1, coefficient.real, coefficient.imag)])
        # The one-dimensional resolvent converges to double precision in one iteration.
        (folder / "mod.def").write_text(mod + "LanczosEps 12\n")
        run(command, folder, calc + "CalcSpec 1\nOutputExVec 1\n",
            NAMES + "PairExcitation pair.def\nSpectrumVec zvo_eigenvec_0\n")
        for rank in range(ranks):
            size, *rows = (folder / "output" / f"zvo_excitedvec_rank_{rank}.dat").read_text().splitlines()
            assert int(size) == len(rows) == int(rank == target // local_states), (folder, rank, rows)
            if rows:
                actual = complex(*map(float, rows[0].split(",")))
                assert abs(actual - phase * coefficient) < TOL, (folder, actual, phase)
        spectrum = (folder / "output/zvo_DynamicalGreen.dat").read_text().splitlines()
        assert len(spectrum) == 5
        for row in spectrum:
            x, y, re, im = map(float, row.split())
            expected = abs(coefficient) ** 2 / (complex(x, y) - digit * sum(fields))
            assert abs(complex(re, im) - expected) < TOL, (folder, row, expected)


if __name__ == "__main__":
    mpi = shlex.split(os.environ.get("MPIRUN", ""))
    ranks = next((int(mpi[i + 1]) for i, arg in enumerate(mpi) if arg in ("-np", "-n")), 1)
    command = mpi + [str(Path(sys.argv[1]).resolve())]
    with tempfile.TemporaryDirectory(prefix="fixed-sector-", dir=".") as work:
        if sys.argv[2] == "basis":
            check_basis(Path(work), command, ranks)
        else:
            check_flips(Path(work), command, ranks, int(sys.argv[2]))
