#!/usr/bin/env python3
"""
Pair-excitation spectra in HubbardGC with several kets and bras, and the projected spectrum.

1. One finite-temperature run with SpectrumNumOp = SpectrumNumBra = 3 (pair excitations, including
   a spin flip and an inter-site term) must reproduce the spectra of separate runs with one ket and
   one bra (PairExcitation + PairExcitationBra) for every (eigenstate, ket, bra).
2. The same run with SpectrumProjectWindow > 0 gives the spectrum without the eigenstates in the
   window; adding back sum_m w_m / (z - E_m) from ProjectedWeight_*.dat must give the spectrum of 1.
   With OmegaOrg = (0, ETA), z = E_n + omega + i ETA, where omega is the frequency in the first two
   columns of DynamicalGreen_*.dat.
3. With the projection, the spectrum at z = E_n + i eta is regular for a tiny eta.
4. Components that the projection removes do not change the projected spectrum: the ket
   n + c N (N the total number, the ground state has a fixed N) gives the spectrum of the ket n.
5. An additional ket or bra file with more operator lines than its header declares is an error.
6. Check the initial ket and bra before storing any incomplete or excess operator.

Usage: compare_hubbardgc_pair_multibra.py <HPhi> [<MPI launcher>]
"""

import cmath
import math
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import sys
import tempfile

NLOOP = 4                      # eigenstates looped over (SpectrumLoopExct)
NOMEGA = 5
OMEGA_MIN = (-1.0, 0.2)
OMEGA_MAX = (1.0, 0.2)
WINDOW = 0.5
# c^+_{i s1} c_{j s2}: density, spin flip, inter-site
OPS = [(0, 0, 0, 0), (0, 0, 0, 1), (1, 0, 0, 0)]

STAN = """model = "HubbardGC"
method = "CG"
lattice = "chain"
L = 2
t = 1.0
U = 4.0
mu = 1.5
exct = 16
EigenVecIO = "out"
"""


def run(cmd, cwd):
    result = subprocess.run(cmd, cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                            universal_newlines=True)
    if result.returncode != 0:
        sys.stdout.write(result.stdout[-3000:])
        raise SystemExit("HPhi failed in {} (exit {})".format(cwd, result.returncode))


def op_rows(op):
    """an operator is (i, s1, j, s2) (coefficient 1) or a list of (i, s1, j, s2, coefficient)"""
    return [tuple(op) + (1.0,)] if isinstance(op[0], int) else list(op)


def write_pair(path, keyword, ops, declared=None):
    """one operator set; its rows are the rows of every operator in ops"""
    rows = [r for op in ops for r in op_rows(op)]
    with open(path, "w") as f:
        f.write("=============================================\n")
        f.write("{} {}\n".format(keyword, len(rows) if declared is None else declared))
        f.write("=============================================\n")
        f.write("=============== Pair Excitation =============\n")
        f.write("=============================================\n")
        for (i, s1, j, s2, c) in rows:
            f.write("{} {} {} {} 1 {:.17g} 0.0\n".format(i, s1, j, s2, c))


def spectrum_dir(parent, name, kets, bras, window=0.0, omega=None, omega_org=(0.0, 0.0),
                 nloop=None, vector="../../output/zvo_eigenvec"):
    """Expert-mode finite-temperature spectrum run in parent/name; returns the directory."""
    d = os.path.join(parent, name)
    os.makedirs(os.path.join(d, "output"), exist_ok=True)
    with open(os.path.join(parent, "output", "zvo_energy.dat")) as f_in, \
            open(os.path.join(d, "output", "zvo_energy.dat"), "w") as f_out:
        f_out.write(f_in.read())
    with open(os.path.join(d, "namelist.def"), "w") as f:
        for key, fn in (("LocSpin", "locspn.def"), ("Trans", "trans.def"), ("CoulombIntra", "coulombintra.def")):
            f.write("{} ../{}\n".format(key, fn))
        f.write("ModPara modpara.def\nCalcMod calcmod.def\nSpectrumVec {}\n".format(vector))
        f.write("PairExcitation pair_ex.def\nPairExcitationBra pair_ex_bra.def\n")
    with open(os.path.join(parent, "calcmod.def")) as f:
        lines = [l for l in f if not (l.split() and l.split()[0] in ("CalcSpec", "OutputEigenVec"))]
    with open(os.path.join(d, "calcmod.def"), "w") as f:
        f.writelines(lines)
        f.write("CalcSpec 1\nOutputEigenVec 0\n")
    with open(os.path.join(parent, "modpara.def")) as f:
        lines = [l for l in f if not (l.split() and l.split()[0] in ("NOmega", "OmegaMax", "OmegaMin", "OmegaOrg"))]
    with open(os.path.join(d, "modpara.def"), "w") as f:
        f.writelines(lines)
        o_min, o_max = (OMEGA_MIN, OMEGA_MAX) if omega is None else omega
        f.write("NOmega {}\nOmegaMin {} {}\nOmegaMax {} {}\nOmegaOrg {} {}\n".format(
            NOMEGA, o_min[0], o_min[1], o_max[0], o_max[1], omega_org[0], omega_org[1]))
        f.write("SpectrumLoopExct {}\n".format(NLOOP if nloop is None else nloop))
        if len(kets) > 1:
            f.write("SpectrumNumOp {}\n".format(len(kets)))
        if len(bras) > 1:
            f.write("SpectrumNumBra {}\n".format(len(bras)))
        if window > 0.0:
            f.write("SpectrumProjectWindow {}\n".format(window))
    write_pair(os.path.join(d, "pair_ex.def"), "NPair", [kets[0]])
    for k in range(1, len(kets)):
        write_pair(os.path.join(d, "pair_ex_{}.def".format(k)), "NPair", [kets[k]])
    write_pair(os.path.join(d, "pair_ex_bra.def"), "NPairExcitationBra", [bras[0]])
    for b in range(1, len(bras)):
        write_pair(os.path.join(d, "pair_ex_bra_{}.def".format(b)), "NPairExcitationBra", [bras[b]])
    return d


def finite(x):
    return cmath.isfinite(x) if isinstance(x, complex) else math.isfinite(x)


def read_spectrum(path):
    """[(omega, G)] with NOMEGA rows of finite values"""
    out = []
    with open(path) as f:
        for line in f:
            w = line.split()
            if len(w) >= 4:
                out.append((complex(float(w[0]), float(w[1])), complex(float(w[2]), float(w[3]))))
    if len(out) != NOMEGA or not all(finite(o) and finite(g) for o, g in out):
        raise SystemExit("{}: expected {} rows of finite values".format(path, NOMEGA))
    return out


def read_weights(path):
    out = []
    with open(path) as f:
        for line in f:
            w = line.split()
            if len(w) >= 4:
                out.append((int(w[0]), float(w[1]), complex(float(w[2]), float(w[3]))))
    if not all(finite(e) and finite(x) for _, e, x in out):
        raise SystemExit("{}: non-finite values".format(path))
    return out


def run_expect_error(cmd, cwd, pattern):
    """HPhi must stop with a nonzero exit status and print pattern"""
    result = subprocess.run(cmd, cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                            universal_newlines=True)
    if result.returncode == 0 or pattern not in result.stdout:
        sys.stdout.write(result.stdout[-3000:])
        raise SystemExit("{}: expected an error containing '{}' (exit {})".format(
            cwd, pattern, result.returncode))


def reconstruct_error(full_dir, proj_dir, energies, nops, eta):
    """max |G_Q + sum_m w_m / (z - E_m) - G| with z = E_n + omega + i eta"""
    worst = 0.0
    for n in range(NLOOP):
        for k in range(nops):
            for b in range(nops):
                name = "zvo_DynamicalGreen_{}_{}_{}.dat".format(n, k, b)
                full = read_spectrum(os.path.join(full_dir, "output", name))
                reg = read_spectrum(os.path.join(proj_dir, "output", name))
                weights = read_weights(os.path.join(
                    proj_dir, "output", "zvo_ProjectedWeight_{}_{}_{}.dat".format(n, k, b)))
                assert all(abs(f[0] - r[0]) < 1e-9 for f, r in zip(full, reg)), "frequency grids differ"
                for (omega, g_full), (_, g_reg) in zip(full, reg):
                    z = energies[n] + omega + 1j * eta
                    g = g_reg + sum(w / (z - e_m) for _, e_m, w in weights)
                    worst = max(worst, abs(g - g_full))
    return worst


def check_energy_input(top, command):
    # Later valid energies must not slide into the slot of a missing state.
    records = (Path(top) / "output/zvo_energy.dat").read_text().splitlines()
    pos = [i for i, line in enumerate(records) if line.split()[:1] == ["Energy"]][1]
    for label, replacement in (
            ("missing", "Energy"), ("omitted", ""), ("infinite", "Energy inf"),
            ("nan", "Energy nan"), ("bad_token", "Energy -3.5x"),
            ("duplicate", records[pos] + "\n" + records[pos]),
            ("repeated_state", "State 1\n" + records[pos])):
        folder = Path(spectrum_dir(top, "energy_" + label, OPS[:2], OPS[:2], window=WINDOW))
        lines = records.copy()
        lines[pos] = replacement
        output = folder / "output"
        (output / "zvo_energy.dat").write_text("\n".join(lines) + "\n")
        run_expect_error(command, folder, "energy record for state 1")
        assert not list(output.glob("zvo_DynamicalGreen*"))
        assert not list(output.glob("zvo_ProjectedWeight*"))
    # A missing energy file must fail collectively even if SetOmega needs it first.
    folder = Path(spectrum_dir(top, "energy_absent", OPS[:2], OPS[:2]))
    (folder / "output/zvo_energy.dat").unlink()
    run_expect_error(command, folder, "cannot open zvo_energy.dat")
    params = folder / "modpara.def"
    params.write_text("".join(line for line in params.read_text().splitlines(True)
                              if not line.startswith("OmegaMin")))
    run_expect_error(command, folder, "cannot open zvo_energy.dat")
    # Unnumbered energy lists from older calculations remain valid.
    folder = Path(spectrum_dir(top, "energy_list", OPS[:2], OPS[:2]))
    (folder / "output/zvo_energy.dat").write_text(
        "".join(line + "\n" for line in records if line.split()[:1] == ["Energy"]))
    run(command, folder)


def main():
    hphi = os.path.abspath(sys.argv[1])
    launcher = shlex.split(sys.argv[2]) if len(sys.argv) > 2 and sys.argv[2] else []
    top = os.getcwd()
    with open("stan.in", "w") as f:
        f.write(STAN)
    run(launcher + [hphi, "-s", "stan.in"], top)
    energies = []
    with open(os.path.join("output", "zvo_energy.dat")) as f:
        for line in f:
            w = line.split()
            if len(w) >= 2 and w[0] == "Energy":
                energies.append(float(w[1]))
    if len(energies) < NLOOP or not all(finite(e) for e in energies):
        raise SystemExit("eigen-energies missing or non-finite")
    check_energy_input(top, launcher + [hphi, "-e", "namelist.def"])

    nops = len(OPS)
    multi = spectrum_dir(top, "multi", OPS, OPS)
    run(launcher + [hphi, "-e", "namelist.def"], multi)
    proj = spectrum_dir(top, "projected", OPS, OPS, window=WINDOW)
    run(launcher + [hphi, "-e", "namelist.def"], proj)
    check_projection_inputs(top, launcher + [hphi, "-e", "namelist.def"])

    # 1. multi-ket/multi-bra vs one ket and one bra per run
    worst_single = 0.0
    for k in range(nops):
        for b in range(nops):
            single = spectrum_dir(top, "single_{}_{}".format(k, b), [OPS[k]], [OPS[b]])
            run(launcher + [hphi, "-e", "namelist.def"], single)
            for n in range(NLOOP):
                ref = read_spectrum(os.path.join(single, "output", "zvo_DynamicalGreen_{}.dat".format(n)))
                got = read_spectrum(os.path.join(multi, "output", "zvo_DynamicalGreen_{}_{}_{}.dat".format(n, k, b)))
                assert all(abs(g[0] - r[0]) < 1e-9 for g, r in zip(got, ref)), "frequency grids differ"
                worst_single = max([worst_single] + [abs(g[1] - r[1]) for g, r in zip(got, ref)])

    # 2. projected spectrum + removed terms vs the full spectrum
    worst_proj = 0.0
    n_weights = 0
    for n in range(NLOOP):
        for k in range(nops):
            for b in range(nops):
                full = read_spectrum(os.path.join(multi, "output", "zvo_DynamicalGreen_{}_{}_{}.dat".format(n, k, b)))
                reg = read_spectrum(os.path.join(proj, "output", "zvo_DynamicalGreen_{}_{}_{}.dat".format(n, k, b)))
                weights = read_weights(os.path.join(proj, "output", "zvo_ProjectedWeight_{}_{}_{}.dat".format(n, k, b)))
                assert any(m == n for m, _, _ in weights), "eigenstate {} missing in its own window".format(n)
                n_weights += len(weights)
                assert all(abs(f[0] - r[0]) < 1e-9 for f, r in zip(full, reg)), "frequency grids differ"
                for (omega, g_full), (_, g_reg) in zip(full, reg):
                    z = energies[n] + omega
                    g = g_reg + sum(w / (z - e_m) for _, e_m, w in weights)
                    err = abs(g - g_full)
                    if not finite(err):
                        raise SystemExit("non-finite reconstructed spectrum")
                    worst_proj = max(worst_proj, err)

    # 3. with the projection, z = E_n + i eta with a tiny eta (zero frequency) is regular: the values
    #    for eta = 1e-8 and 1e-6 agree (the projected spectrum is analytic within the window)
    zero_real = spectrum_dir(top, "zero_real", OPS, OPS, window=WINDOW, omega=((0.0, 1e-8), (0.5, 1e-8)))
    run(launcher + [hphi, "-e", "namelist.def"], zero_real)
    zero_imag = spectrum_dir(top, "zero_imag", OPS, OPS, window=WINDOW, omega=((0.0, 1e-6), (0.5, 1e-6)))
    run(launcher + [hphi, "-e", "namelist.def"], zero_imag)
    worst_zero = 0.0
    for n in range(NLOOP):
        for k in range(nops):
            for b in range(nops):
                gr = read_spectrum(os.path.join(zero_real, "output", "zvo_DynamicalGreen_{}_{}_{}.dat".format(n, k, b)))
                gi = read_spectrum(os.path.join(zero_imag, "output", "zvo_DynamicalGreen_{}_{}_{}.dat".format(n, k, b)))
                if abs(gr[0][0] - 1e-8j) > 1e-9 or abs(gi[0][0] - 1e-6j) > 1e-9:
                    raise SystemExit("unexpected frequencies {} {}".format(gr[0][0], gi[0][0]))
                worst_zero = max(worst_zero, abs(gr[0][1] - gi[0][1]))

    # 2b. imaginary part of OmegaOrg: z = E_n + omega + i ETA
    ETA = 0.3
    multi_im = spectrum_dir(top, "multi_im", OPS, OPS, omega_org=(0.0, ETA))
    run(launcher + [hphi, "-e", "namelist.def"], multi_im)
    proj_im = spectrum_dir(top, "projected_im", OPS, OPS, window=WINDOW, omega_org=(0.0, ETA))
    run(launcher + [hphi, "-e", "namelist.def"], proj_im)
    worst_im = reconstruct_error(multi_im, proj_im, energies, nops, ETA)
    worst_im_noshift = reconstruct_error(multi_im, proj_im, energies, nops, 0.0)

    # 4. ket n + c N: the projection removes c N|0>, the projected spectrum of the ground state is
    #    that of the ket n. Bras n(0 up) and n(1 up) (the projection needs SpectrumNumBra > 1).
    dens = [(0, 0, 0, 0), (0, 1, 0, 1), (1, 0, 1, 0), (1, 1, 1, 1)]
    scales = [1e6, 1e10]
    kets = [dens[0]] + [[(0, 0, 0, 0, 1.0 + c)] + [d + (c,) for d in dens[1:]] for c in scales]
    bras = [dens[0], dens[2]]
    cancel = spectrum_dir(top, "cancel", kets, bras, window=WINDOW)
    run(launcher + [hphi, "-e", "namelist.def"], cancel)
    worst_cancel = []
    g_scale = 0.0
    for b in range(len(bras)):
        ref = read_spectrum(os.path.join(cancel, "output", "zvo_DynamicalGreen_0_0_{}.dat".format(b)))
        g_scale = max([g_scale] + [abs(g) for _, g in ref])
    for k, c in enumerate(scales, start=1):
        worst = 0.0
        for b in range(len(bras)):
            ref = read_spectrum(os.path.join(cancel, "output", "zvo_DynamicalGreen_0_0_{}.dat".format(b)))
            got = read_spectrum(os.path.join(cancel, "output", "zvo_DynamicalGreen_0_{}_{}.dat".format(k, b)))
            worst = max([worst] + [abs(g[1] - r[1]) for g, r in zip(got, ref)])
        worst_cancel.append((c, worst))

    # 5. more operator lines than declared in an additional ket or bra file
    for fname, keyword in (("pair_ex_1.def", "NPair"), ("pair_ex_bra_1.def", "NPairExcitationBra")):
        d = spectrum_dir(top, "extra_" + fname.split(".")[0], OPS, OPS)
        write_pair(os.path.join(d, fname), keyword, [dens[0], dens[2]], declared=1)
        run_expect_error(launcher + [hphi, "-e", "namelist.def"], d, "more operator lines")

    # 6. The second row must not inherit the previous imaginary coefficient.
    for fname in ("pair_ex.def", "pair_ex_bra.def"):
        d = spectrum_dir(top, "initial_" + fname, OPS[:2], OPS[:2])
        path = os.path.join(d, fname)
        with open(path) as f:
            header = f.readlines()[:5]
        def write_rows(count, second):
            header[1] = "{} {}\n".format(header[1].split()[0], count)
            with open(path, "w") as f:
                f.writelines(header)
                f.write("0 0 0 0 1 1.0 0.3\n" + second + "\n")

        valid = "1 0 1 0 1 0.5 0"
        for count, row in ((2, "1 0 1 0 1 0.5"), (2, "1 0 1 0 1 0.5 nan"),
                           (2, "1 0 1 0 2 0.5 0"), (2, "1 0 1 2 1 0.5 0"), (1, valid)):
            write_rows(count, row)
            run_expect_error(launcher + [hphi, "-e", "namelist.def"], d, "operator 2 in " + fname)
        write_rows(2, valid)
        run(launcher + [hphi, "-e", "namelist.def"], d)

    print("multi-ket/multi-bra vs single runs: max |diff| = {:.3e}".format(worst_single))
    print("projected, z = E_n + 1e-8 i vs E_n + 1e-6 i: max |diff| = {:.3e}".format(worst_zero))
    print("projected + removed terms vs full:  max |diff| = {:.3e} ({} weights)".format(worst_proj, n_weights))
    print("OmegaOrg = (0, {}): projected + removed terms vs full: max |diff| = {:.3e} "
          "(without i {} in z: {:.3e})".format(ETA, worst_im, ETA, worst_im_noshift))
    print("ground state, bra n: max |G| = {:.3e}".format(g_scale))
    for c, worst in worst_cancel:
        print("ket n + {:g} N vs ket n, projected: max |diff| = {:.3e}".format(c, worst))
    print("additional files with more operator lines than declared: rejected")
    ok = all(finite(x) for x in (worst_single, worst_proj, worst_zero, worst_im)) \
        and worst_single <= 1e-10 and worst_proj <= 1e-8 and worst_zero <= 1e-4 \
        and worst_im <= 1e-8 and worst_im_noshift > 1e-3 and g_scale > 1e-3
    # the ket n + c N is rounded to about 1e-16 c before the projection
    ok = ok and all(finite(w) and w <= 1e-14 * c for c, w in worst_cancel)
    if not ok:
        raise SystemExit("compare_hubbardgc_pair_multibra: FAILED")
    print("compare_hubbardgc_pair_multibra: OK")


def check_projection_inputs(top, command):
    # State 2 is outside the loop but degenerate with state 1. Damage only
    # rank zero's copy, so a parallel run also checks collective failure.
    for case in ("missing", "truncated", "unused"):
        with tempfile.TemporaryDirectory(dir=top) as d:
            spectrum_dir(top, d, OPS[:2], OPS[:2], window=WINDOW, nloop=2, vector="zvo_eigenvec")
            output = os.path.join(d, "output")
            for name in os.listdir(os.path.join(top, "output")):
                # No window uses state 15, so it must not be required.
                if not name.startswith("zvo_eigenvec_") or name.startswith("zvo_eigenvec_15_"):
                    continue
                target = name == "zvo_eigenvec_2_rank_0.dat"
                if target and case == "missing":
                    continue
                path = os.path.join(output, name)
                shutil.copyfile(os.path.join(top, "output", name), path)
                if target and case == "truncated":
                    os.truncate(path, os.path.getsize(path) - 1)
            if case == "unused":
                run(command, d)
                read_spectrum(os.path.join(output, "zvo_DynamicalGreen_1_0_0.dat"))
            else:
                run_expect_error(command, d, "eigenvector preflight failed at index 2")
                assert not any(name.startswith(("zvo_DynamicalGreen", "zvo_ProjectedWeight"))
                               for name in os.listdir(output))


if __name__ == "__main__":
    main()
