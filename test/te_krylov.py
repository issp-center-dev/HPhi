"""Real-time evolution by the Krylov subspace method (TEKrylovDim > 0 in ModPara).

Every run is checked to have used the propagator it was meant to use: the
Krylov runs print a line and write TEKrylov.dat, the Taylor runs do neither
(a TEKrylov keyword left in modpara.def would compare the method with itself).

1. Transverse-field Ising chain (8 sites, quench of the field), against
   exp(-i H t) of numpy applied to the initial vector that HPhi read:
   the error follows TEKrylovTol (it is a tolerance per time step), a loose
   tolerance and a low order of the Taylor expansion are measurably wrong,
   the norm stays one, the energy is conserved, a time step far too long for
   the Taylor expansion is done by sub-steps, and TEKrylov.dat records the cost.
2. Restart: 2N steps at once and N steps, restart, N steps give the same
   series and the same final vector; a run with the Taylor expansion can be
   continued by the Krylov subspace method.
3. Failures stop all the processes with a message: the tolerance cannot be
   reached (too small a subspace, too few products), invalid keywords.
4. Hubbard chain (6 sites), quench of U: the double occupancy and the energy
   against numpy, the vector against the Taylor expansion.
5. Time-dependent Hamiltonian (laser pulse, as a table and as the Laser
   file): the same vector as the Taylor expansion at the same time step.

The parts with the Hubbard model need 1 or 4 processes and are skipped otherwise.
"""
import os
import shutil
import struct

import numpy as np

import restart_common as rc

KRYLOV_MARK = "Start: TimeEvolution by Krylov Subspace Method"
TAYLOR_MARK = "Start: TimeEvolution by Taylor Expansion"
COST = "TEKrylov.dat"
SITES = 8
ISING = 'model = "SpinGC"\nlattice = "chain"\nL = {}\nJz = -1.0\nGamma = {{}}\n'.format(SITES)
HUBBARD = 'model = "Hubbard"\nlattice = "chain"\nL = 6\nt = 1.0\nU = 4.0\nnelec = 6\n2Sz = 0\n'
ROUND = 1e-12  # rounding of the reference and of the files


def ising(gamma):
    """H = - sum_i S^z_i S^z_{i+1} - gamma sum_i S^x_i (periodic), bit i = site i."""
    dim = 1 << SITES
    ham = np.zeros((dim, dim))
    for s in range(dim):
        for i in range(SITES):
            j = (i + 1) % SITES
            ham[s, s] -= (((s >> i) & 1) - 0.5) * (((s >> j) & 1) - 0.5)
            ham[s ^ (1 << i), s] -= 0.5 * gamma
    return ham


def hubbard(sites, nup, ndown, u):
    """Hubbard chain (periodic, t = 1) in the sector (nup, ndown), and the double occupancy."""
    masks = lambda n: [m for m in range(1 << sites) if bin(m).count("1") == n]
    ups, downs = masks(nup), masks(ndown)
    index = {(a, b): k for k, (a, b) in enumerate((a, b) for a in ups for b in downs)}
    ham = np.zeros((len(index), len(index)))
    doublon = np.zeros(len(index))

    def hop(mask, i, j):
        """c^dagger_i c_j on one spin species: (new mask, sign) or None."""
        if not (mask >> j) & 1 or (mask >> i) & 1:
            return None
        lo, hi = min(i, j), max(i, j)
        between = bin(mask & (((1 << hi) - 1) ^ ((1 << (lo + 1)) - 1))).count("1")
        return mask ^ (1 << i) ^ (1 << j), -1.0 if between % 2 else 1.0

    for (a, b), k in index.items():
        doublon[k] = bin(a & b).count("1")
        ham[k, k] += u * doublon[k]
        for i in range(sites):
            for i2, j2 in ((i, (i + 1) % sites), ((i + 1) % sites, i)):
                moved = hop(a, i2, j2)
                if moved:
                    ham[index[(moved[0], b)], k] -= moved[1]
                moved = hop(b, i2, j2)
                if moved:
                    ham[index[(a, moved[0])], k] -= moved[1]
    return ham, doublon


def read_vector(path, stem):
    """The raw vector files of all the processes as one vector, and the step in the header."""
    files = sorted((path / "output").glob(stem + "_rank_*.dat"), key=lambda p: int(p.stem.split("rank_")[1]))
    assert files, (path, stem)
    steps, pieces = set(), []
    for source in files:
        data = source.read_bytes()
        step, dim = struct.unpack_from("=iQ", data)
        assert len(data) == 12 + 16 * (dim + 1), (source, dim, len(data))
        steps.add(step)
        pieces.append(np.frombuffer(data, dtype="=c16", offset=12)[1:].copy())
    assert len(steps) == 1, steps
    return np.concatenate(pieces), steps.pop()


def ground_state(path, stan):
    """CG ground state, kept as seed_eigenvec_0 (the TE runs overwrite zvo_eigenvec_0)."""
    rc.generate(path, stan + 'method = "CG"\n')
    rc.set_key(path, "calcmod.def", "OutputEigenVec", 1)
    rc.run(path, "cg")
    for p in (path / "output").glob("zvo_eigenvec_0_rank_*.dat"):
        shutil.copyfile(str(p), str(p.with_name(p.name.replace("zvo_", "seed_"))))
    return read_vector(path, "seed_eigenvec_0")[0]


def te_files(path, stan, dt, nstep):
    """Expert-mode files of a time evolution of nstep steps from the seed vector."""
    rc.generate(path, stan + 'method = "Time-Evolution"\nEigenvecIO = "in"\ndt = {!r}\nlanczos_max = {}\n'
                .format(dt, nstep + 1))
    rc.set_key(path, "calcmod.def", "OutputEigenVec", 1)
    rc.set_key(path, "modpara.def", "OutputInterval", nstep)
    rc.set_key(path, "modpara.def", "ExpecInterval", nstep)
    names = path / "namelist.def"
    names.write_text("".join(line + "\n" for line in names.read_text().splitlines()
                             if not line.lstrip().startswith("SpectrumVec")) + "SpectrumVec seed_eigenvec_0\n")


class Result:
    def __init__(self, path, text, krylov):
        self.text = text
        self.vector, self.step = read_vector(path, "zvo_eigenvec_0")
        self.norm = rc.rows(path, "Norm.dat")
        self.ss = rc.rows(path, "SS.dat")
        self.cost = rc.rows(path, COST) if krylov else None


def te_run(path, label, expand=10, fail=None, timeout=300, first=1, **krylov):
    """One time evolution: Taylor expansion of order expand, or Krylov with the given TEKrylov* keys."""
    rc.set_key(path, "modpara.def", "ExpandCoef", expand)
    rc.drop_key(path, "modpara.def", "TEKrylov")
    for key, value in krylov.items():
        rc.set_key(path, "modpara.def", "TEKrylov" + key, value)
    # (TEKrylov.dat is deliberately not removed here: a run with the Taylor
    # expansion must not leave that of an earlier run behind)
    for stale in (path / "output").glob("zvo_eigenvec_*"):
        stale.unlink()
    text = rc.run(path, label, fail=fail, timeout=timeout)
    if fail is not None:
        return text
    # which propagator ran
    used = "Dim" in krylov and int(krylov["Dim"]) > 0
    assert (KRYLOV_MARK in text) == used and (TAYLOR_MARK in text) != used, text
    assert (path / "output" / COST).exists() == used, label
    result = Result(path, text, used)
    if used:
        cost = np.atleast_2d(result.cost)
        assert cost.shape[0] == result.norm.shape[0] and np.all(cost[:, 4] == result.norm[:, 2])
        # (with a time table the first row is the initial state: first = 1)
        assert np.all(cost[:first, 1:4] == 0)
        assert np.all(cost[first:, 1] >= 2) and np.all(cost[first:, 2] >= 1) and np.all(cost[first:, 3] >= 0)
        total = "{} time steps, {} products".format(cost.shape[0] - first, int(cost[:, 1].sum()))
        assert total in text, (total, text)
        result.cost = cost
        budget = int(krylov.get("MaxIter", 100 * int(krylov["Dim"])))
        assert "TEKrylovMaxIter = {}.".format(budget) in text, text
    # CHECK_Memory.dat counts the 7 vectors of the time evolution and those of the Krylov subspace
    memory = (path / "output" / "CHECK_Memory.dat").read_text().split()
    local = int(memory[memory.index("DIMENSION") + 1].split("=")[1])
    vectors = 7 + (int(krylov["Dim"]) if used else 0)
    assert abs(float(memory[-2].split("=")[1]) - vectors * local * 16e-9) < 6e-7, (memory, vectors)
    return result


def spin_chain(root):
    path = root / "spin"
    psi0 = ground_state(path, ISING.format(1.5))
    energy, vec = np.linalg.eigh(ising(0.5))
    exact = lambda t: vec @ (np.exp(-1j * energy * t) * (vec.T @ psi0))
    assert abs(np.linalg.norm(psi0) - 1) < 1e-12
    e_quench = np.vdot(psi0, ising(0.5) @ psi0).real

    # --- accuracy against the exact propagation, T = 4 in 20 steps
    dt, nstep = 0.2, 20
    te_files(path, ISING.format(0.5), dt, nstep)
    ref = exact(dt * nstep)
    assert np.linalg.norm(ref - psi0) > 0.5  # the state does move
    taylor = te_run(path, "taylor30", expand=30)
    assert taylor.step == nstep + 1
    err_taylor = np.linalg.norm(taylor.vector - ref)
    assert err_taylor < ROUND, err_taylor
    low = te_run(path, "taylor4", expand=4)
    err_low = np.linalg.norm(low.vector - ref)
    assert err_low > 1e-6, err_low
    print("spin chain, dt = {}, {} steps: Taylor order 30 error {:.1e}, order 4 error {:.1e}"
          .format(dt, nstep, err_taylor, err_low), flush=True)
    errors = {}
    for tol in (1e-4, 1e-6, 1e-9, 1e-12):
        run = te_run(path, "krylov{:g}".format(tol), Dim=20, Tol=tol)
        err = errors[tol] = np.linalg.norm(run.vector - ref)
        estimate = run.cost[:, 3].sum()
        # the tolerance is that of one time step: the errors of the steps add up
        assert err < 2 * nstep * tol + ROUND, (tol, err)
        assert np.all(run.cost[1:, 3] <= tol)
        assert np.max(abs(run.norm[:, 1] - 1)) < 1e-13
        assert np.max(abs(run.ss[:, 1] - e_quench)) < 10 * nstep * tol + 1e-11
        assert np.linalg.norm(run.vector - taylor.vector) < 2 * nstep * tol + 2 * ROUND
        print("  TEKrylovTol = {:g}: error {:.1e}, sum of the estimates {:.1e}, {:.1f} products per step"
              .format(tol, err, estimate, run.cost[1:, 1].mean()), flush=True)
    # a loose tolerance is measurably wrong, and tightening it helps
    assert errors[1e-4] > 1e-7 and errors[1e-6] > 1e-9, errors
    assert errors[1e-12] < 1e-3 * errors[1e-6] < 1e-3 * errors[1e-4], errors
    # TEKrylovMaxIter large enough changes nothing; ExpandCoef is not used
    same = te_run(path, "krylov_expand", expand=3, Dim=20, Tol=1e-12, MaxIter=400)
    assert np.linalg.norm(same.vector - ref) == errors[1e-12]

    # --- a time step far beyond the reach of the Taylor expansion: T = 10 in 2 steps
    dt, nstep = 5.0, 2
    te_files(path, ISING.format(0.5), dt, nstep)
    ref = exact(dt * nstep)
    taylor = te_run(path, "long_taylor10", expand=10)
    assert np.linalg.norm(taylor.vector - ref) > 1e-2 and np.max(abs(taylor.norm[:, 1] - 1)) > 1e-2
    for dim, substeps in ((40, False), (6, True)):
        run = te_run(path, "long_krylov{}".format(dim), Dim=dim, Tol=1e-11, MaxIter=4000)
        err = np.linalg.norm(run.vector - ref)
        assert err < 2 * nstep * 1e-11 + ROUND, (dim, err)
        assert np.max(abs(run.norm[:, 1] - 1)) < 1e-13
        assert np.all(run.cost[1:, 2] > 1) == substeps, run.cost
        print("spin chain, dt = {}: TEKrylovDim = {}: error {:.1e}, {:.0f} products and {:.0f} sub-steps per step"
              .format(dt, dim, err, run.cost[1:, 1].mean(), run.cost[1:, 2].mean()), flush=True)

    # --- failures (all the processes must stop: the test would time out otherwise)
    te_run(path, "fail_dim", Dim=3, Tol=1e-30, timeout=120,
           fail="no part of the time step can be done within TEKrylovTol")
    te_run(path, "fail_iter", Dim=10, MaxIter=5, timeout=120, fail="covered only the part")
    te_run(path, "fail_small", Dim=2, Tol=1e-14, timeout=120, fail="covered only the part")
    for keys, message in [
            (dict(Dim=1), "TEKrylovDim must be 0 (off) or an integer from 2 to 1073741815 (got 1)"),
            (dict(Dim=-4), "TEKrylovDim must be 0 (off) or an integer from 2 to 1073741815."),
            (dict(Dim=2.5), "TEKrylovDim must be 0 (off) or an integer from 2 to 1073741815."),
            (dict(Dim=1073741816), "TEKrylovDim must be 0 (off) or an integer from 2 to 1073741815 (got 1073741816)"),
            (dict(Dim=10, Tol=0), "TEKrylovTol must be a positive number"),
            (dict(Dim=10, Tol=-1e-8), "TEKrylovTol must be a positive number"),
            (dict(Dim=10, Tol="nan"), "TEKrylovTol must be a positive number"),
            (dict(Dim=10, MaxIter=0), "TEKrylovMaxIter must be a positive integer less than INT_MAX"),
            (dict(Dim=10, MaxIter=1.5), "TEKrylovMaxIter must be a positive integer less than INT_MAX"),
            (dict(Dim=10, MaxIter=-3), "TEKrylovMaxIter must be a positive integer less than INT_MAX"),
            (dict(Tol=1e-8), "used only with TEKrylovDim > 0"),
            (dict(Dim=0, MaxIter=30), "used only with TEKrylovDim > 0")]:
        te_run(path, "invalid", timeout=120, fail=message, **keys)
    # TEKrylovDim = 0 is the Taylor expansion
    off = te_run(path, "off", expand=10, Dim=0)
    assert np.array_equal(off.vector, taylor.vector)
    print("failures and invalid keywords PASS", flush=True)
    return path


def series(path):
    return {name: rc.rows(path, name) for name in ("SS.dat", "Norm.dat", "Flct.dat", COST)
            if (path / "output" / name).exists()}


def restart(root, spin):
    """2N steps at once against N steps, restart, N steps."""
    dt, nstep = 0.2, 12
    te_files(spin, ISING.format(0.5), dt, nstep)
    rc.set_key(spin, "modpara.def", "OutputInterval", nstep // 2)
    rc.set_key(spin, "modpara.def", "ExpecInterval", 1)
    keys = dict(Dim=12, Tol=1e-12)
    for first in ("krylov", "taylor"):
        ref = root / ("restart_ref_" + first)
        shutil.copytree(str(spin), str(ref))
        cont = root / ("restart_cont_" + first)
        shutil.copytree(str(spin), str(cont))
        full = te_run(ref, "reference", **keys)
        rc.set_key(cont, "modpara.def", "Lanczos_max", nstep // 2)
        rc.set_key(cont, "calcmod.def", "ReStart", 1)
        cost = cont / "output" / COST
        if first == "krylov":
            te_run(cont, "first", **keys)
            # rows of steps at and beyond the restart (an interrupted run) are dropped
            cost.write_text(cost.read_text() + "9.9 99 9 9.0e-01 {}\n9.9 99 9 9.0e-01 {}\n"
                            .format(nstep // 2, nstep // 2 + 3))
        else:
            # an earlier Krylov run in the same directory (other tolerance): the new
            # run with the Taylor expansion removes its TEKrylov.dat, which would
            # otherwise be taken for the history of the run continued below
            rc.set_key(cont, "calcmod.def", "ReStart", 0)
            rc.set_key(cont, "modpara.def", "Lanczos_max", nstep + 1)
            te_run(cont, "earlier", Dim=12, Tol=1e-6)
            assert cost.exists()
            rc.set_key(cont, "modpara.def", "Lanczos_max", nstep // 2)
            rc.set_key(cont, "calcmod.def", "ReStart", 1)
            te_run(cont, "first", expand=30)
            assert not cost.exists()
        saved = rc.manifest(cont)
        assert saved is not None and saved[1][0]["step"] == nstep // 2
        rc.set_key(cont, "modpara.def", "Lanczos_max", nstep + 1)
        rc.set_key(cont, "calcmod.def", "ReStart", 3)
        rc.set_key(cont, "calcmod.def", "InputEigenVec", 0)
        rc.set_key(cont, "modpara.def", "ExpandCoef", 10)
        for key, value in keys.items():
            rc.set_key(cont, "modpara.def", "TEKrylov" + key, value)
        text = rc.run(cont, "second")
        assert KRYLOV_MARK in text
        vector, step = read_vector(cont, "zvo_eigenvec_0")
        assert step == full.step
        expected, found = series(ref), series(cont)
        assert set(expected) == set(found) and COST in found
        if first == "krylov":
            # the same arithmetic in both runs: identical up to the rounding of the checkpoint
            for name in expected:
                np.testing.assert_allclose(found[name], expected[name], atol=5e-12, rtol=0, err_msg=name)
            assert np.array_equal(found[COST][:, [1, 2, 4]], expected[COST][:, [1, 2, 4]])
            diff = np.linalg.norm(vector - full.vector)
            assert diff < 1e-13, diff
        else:
            # Taylor expansion for the first half: the cost file starts at the restart
            assert np.array_equal(found[COST][:, 4], np.arange(nstep // 2, nstep + 1))
            assert np.array_equal(found["Norm.dat"][:, 2], np.arange(nstep + 1))
            np.testing.assert_allclose(found["SS.dat"], expected["SS.dat"], atol=1e-10, rtol=0)
            diff = np.linalg.norm(vector - full.vector)
            assert diff < 2 * nstep * keys["Tol"] + ROUND, diff
        print("restart after a first half with {}: final vector differs by {:.1e}".format(first, diff), flush=True)
    # rows whose steps do not increase are not a history: the file is started anew
    # (Krylov), or removed (Taylor)
    for second in ("krylov", "taylor"):
        odd = root / ("restart_odd_" + second)
        shutil.copytree(str(spin), str(odd))
        rc.set_key(odd, "modpara.def", "Lanczos_max", nstep // 2)
        rc.set_key(odd, "calcmod.def", "ReStart", 1)
        te_run(odd, "first", **keys)
        cost = odd / "output" / COST
        lines = cost.read_text().splitlines()
        cost.write_text("\n".join(lines[:3] + [lines[2]] + lines[3:]) + "\n")
        rc.set_key(odd, "modpara.def", "Lanczos_max", nstep + 1)
        rc.set_key(odd, "calcmod.def", "ReStart", 3)
        rc.set_key(odd, "calcmod.def", "InputEigenVec", 0)
        if second == "taylor":
            rc.drop_key(odd, "modpara.def", "TEKrylov")
            # (a consistent file would be kept, with the rows before the restart: checked below)
        text = rc.run(odd, "second")
        if second == "krylov":
            assert "are not those of the continued run" in text
            assert np.array_equal(rc.rows(odd, COST)[:, 4], np.arange(nstep // 2, nstep + 1))
        else:
            assert not cost.exists()
    # Krylov, then a restart with the Taylor expansion: the rows before the restart stay
    kept = root / "restart_kept"
    shutil.copytree(str(spin), str(kept))
    rc.set_key(kept, "modpara.def", "Lanczos_max", nstep // 2)
    rc.set_key(kept, "calcmod.def", "ReStart", 1)
    te_run(kept, "first", **keys)
    before = (kept / "output" / COST).read_text()
    rc.set_key(kept, "modpara.def", "Lanczos_max", nstep + 1)
    rc.set_key(kept, "calcmod.def", "ReStart", 3)
    rc.set_key(kept, "calcmod.def", "InputEigenVec", 0)
    rc.drop_key(kept, "modpara.def", "TEKrylov")
    assert TAYLOR_MARK in rc.run(kept, "second")
    assert (kept / "output" / COST).read_text() == before
    assert np.array_equal(rc.rows(kept, "Norm.dat")[:, 2], np.arange(nstep + 1))
    print("TEKrylov.dat across runs and restarts PASS", flush=True)


def unused_file(root, spin):
    """The Taylor expansion does not use TEKrylov.dat: it must never fail because of it."""
    warning = "it is not a record of this run"
    outputs = {}
    for case in ("absent", "removable", "blocked", "empty_dir"):
        path = root / ("unused_" + case)
        shutil.copytree(str(spin), str(path))
        cost = path / "output" / COST
        if cost.exists():
            cost.unlink()
        if case == "removable":
            cost.write_text(" # of an earlier run\n0.0 0 0 0.0 0\n")
        elif case == "blocked":
            # cannot be removed: a directory which is not empty
            cost.mkdir()
            (cost / "keep").write_text("x\n")
        elif case == "empty_dir":
            cost.mkdir()
        rc.set_key(path, "modpara.def", "ExpandCoef", 10)
        rc.drop_key(path, "modpara.def", "TEKrylov")
        text = rc.run(path, "taylor")
        assert TAYLOR_MARK in text and "End  : TimeEvolution by Taylor Expansion" in text
        assert (warning in text) == (case in ("blocked", "empty_dir")), text
        if case in ("blocked", "empty_dir"):
            assert cost.is_dir()
        else:
            assert not cost.exists()
        if case == "blocked":
            assert (cost / "keep").exists()
        outputs[case] = {name: (path / "output" / name).read_bytes() for name in ("SS.dat", "Norm.dat", "Flct.dat")}
        outputs[case]["vector"] = read_vector(path, "zvo_eigenvec_0")[0].tobytes()
        if case == "empty_dir":
            # A Krylov run needs its cost log. All ranks must stop before
            # replacing the time series left by the previous calculation.
            rc.set_key(path, "modpara.def", "TEKrylovDim", 8)
            rc.run(path, "krylov_blocked", fail="cannot safely update", timeout=60)
            assert cost.is_dir()
            for name in ("SS.dat", "Norm.dat", "Flct.dat"):
                assert (path / "output" / name).read_bytes() == outputs[case][name]
    assert all(result == outputs["absent"] for result in outputs.values())
    # the same on a restart with the Taylor expansion
    reference = None
    cases = ["absent", "blocked", "part_link"]
    if hasattr(os, "mkfifo") and rc.mpi_size() == 1:
        cases.extend(["pipe", "part_pipe"])
    for case in cases:
        path = root / ("unused_restart_" + case)
        shutil.copytree(str(spin), str(path))
        cost = path / "output" / COST
        if cost.exists():
            cost.unlink()
        rc.set_key(path, "modpara.def", "ExpandCoef", 10)
        rc.drop_key(path, "modpara.def", "TEKrylov")
        steps = int(rc.rows(root / "unused_absent", "Norm.dat")[-1, 2])
        rc.set_key(path, "modpara.def", "Lanczos_max", steps // 2)
        rc.set_key(path, "calcmod.def", "ReStart", 1)
        rc.run(path, "first")
        if case == "blocked":
            cost.mkdir()
            (cost / "keep").write_text("x\n")
        elif case == "part_link":
            cost.write_text("# earlier run\n")
            (cost.parent / "keep").write_text("unrelated\n")
            cost.with_name(COST + ".part").symlink_to("keep")
        elif case == "pipe":
            os.mkfifo(cost)
        elif case == "part_pipe":
            cost.write_text("# earlier run\n")
            os.mkfifo(str(cost) + ".part")
        rc.set_key(path, "modpara.def", "Lanczos_max", steps + 1)
        rc.set_key(path, "calcmod.def", "ReStart", 3)
        rc.set_key(path, "calcmod.def", "InputEigenVec", 0)
        text = rc.run(path, "second", timeout=30 if case.endswith("pipe") else 600)
        assert "End  : TimeEvolution by Taylor Expansion" in text
        assert (warning in text) == (case != "absent"), text
        if case == "part_link":
            assert cost.read_text() == "# earlier run\n"
            assert cost.with_name(COST + ".part").is_symlink()
            assert (cost.parent / "keep").read_text() == "unrelated\n"
        elif case == "pipe":
            assert cost.is_fifo()
        elif case == "part_pipe":
            assert cost.read_text() == "# earlier run\n"
            assert cost.with_name(COST + ".part").is_fifo()
        found = {name: (path / "output" / name).read_bytes() for name in ("SS.dat", "Norm.dat", "Flct.dat")}
        if reference is None:
            reference = found
            np.testing.assert_allclose(rc.rows(path, "SS.dat"), rc.rows(root / "unused_absent", "SS.dat"),
                                       atol=5e-12, rtol=0)
        assert found == reference
    print("Taylor expansion with a TEKrylov.dat which cannot be removed PASS", flush=True)


def other_calctype(root):
    """TEKrylovDim outside of the time evolution is refused."""
    path = root / "cg"
    rc.generate(path, ISING.format(1.5) + 'method = "CG"\n')
    rc.set_key(path, "modpara.def", "TEKrylovDim", 10)
    rc.run(path, "cg", timeout=120, fail="TEKrylovDim is used only by the real-time evolution")


def hubbard_quench(root):
    path = root / "hubbard"
    ground_state(path, HUBBARD)
    quench = -2.0
    dt, nstep = 0.1, 20
    te_files(path, HUBBARD + 'PumpType = "Quench"\nUquench = {}\n'.format(quench), dt, nstep)
    rc.set_key(path, "modpara.def", "ExpecInterval", 1)
    # reference of numpy: ground state at U = 4, evolution at U = 4 + Uquench
    h0, doublon = hubbard(6, 3, 3, 4.0)
    energy, vec = np.linalg.eigh(h0)
    assert energy[1] - energy[0] > 1e-3
    ground = vec[:, 0]
    h1 = h0 + quench * np.diag(doublon)
    e1, v1 = np.linalg.eigh(h1)
    amp = v1.T @ ground
    times = dt * np.arange(nstep + 1)
    d_exact = []
    for t in times:
        psi = v1 @ (np.exp(-1j * e1 * t) * amp)
        d_exact.append(np.vdot(psi, doublon * psi).real)
    d_exact = np.array(d_exact)
    assert np.ptp(d_exact) > 0.05  # the double occupancy does change
    e_exact = np.vdot(ground, h1 @ ground).real

    taylor = te_run(path, "taylor30", expand=30)
    krylov = te_run(path, "krylov", Dim=20, Tol=1e-12)
    loose = te_run(path, "krylov_loose", Dim=20, Tol=1e-4)
    for name, run, tol in (("Taylor order 30", taylor, 1e-7), ("Krylov 1e-12", krylov, 1e-7)):
        np.testing.assert_allclose(run.ss[:, 0], times, atol=1e-12, rtol=0)
        d_err = np.max(abs(run.ss[:, 3] - d_exact))
        e_err = np.max(abs(run.ss[:, 1] - e_exact))
        # (limited by the accuracy of the ground state of the CG method)
        assert d_err < tol and e_err < tol, (name, d_err, e_err)
        assert np.max(abs(run.norm[:, 1] - 1)) < 1e-12
        print("Hubbard chain, quench of U, {}: double occupancy within {:.1e}, energy within {:.1e} of numpy"
              .format(name, d_err, e_err), flush=True)
    diff = np.linalg.norm(krylov.vector - taylor.vector)
    assert diff < 2 * nstep * 1e-12 + ROUND, diff
    diff_loose = np.linalg.norm(loose.vector - taylor.vector)
    assert 1e-8 < diff_loose < 2 * nstep * 1e-4, diff_loose
    print("  vector: Krylov 1e-12 against Taylor {:.1e}, Krylov 1e-4 against Taylor {:.1e}, {:.1f} products per step"
          .format(diff, diff_loose, krylov.cost[1:, 1].mean()), flush=True)
    return path


def time_dependent(root, hub):
    """H(t): the Krylov propagator takes the Hamiltonian of each step where the Taylor expansion does."""
    path = root / "pulse"
    shutil.copytree(str(hub), str(path))
    dt, nstep = 0.05, 40
    te_files(path, HUBBARD + 'PumpType = "Pulse Laser"\nVecPotW = 0.0\nVecPotL = 0.8\n'
             'tshift = 1.0\ntdump = 0.5\nfreq = 2.0\n', dt, nstep)
    rc.set_key(path, "modpara.def", "ExpecInterval", 1)
    taylor = te_run(path, "taylor40", expand=40)
    assert np.ptp(taylor.ss[:, 1]) > 1.0  # the pulse does work on the system
    krylov = te_run(path, "krylov", Dim=20, Tol=1e-12)
    diff = np.linalg.norm(krylov.vector - taylor.vector)
    assert diff < 2 * nstep * 1e-12 + ROUND, diff
    np.testing.assert_allclose(krylov.ss, taylor.ss, atol=1e-9, rtol=0)
    loose = te_run(path, "krylov_loose", Dim=20, Tol=1e-4)
    assert np.linalg.norm(loose.vector - taylor.vector) > 1e-8
    print("Hubbard chain, laser pulse (table), dt = {}: Krylov against Taylor order 40: {:.1e}, "
          "{:.1f} products per step".format(dt, diff, krylov.cost[1:, 1].mean()), flush=True)

    # the Laser file (the hopping is recomputed from the vector potential at each step)
    import restart_te_contract as fixture
    path = fixture.build_raw_laser(root / "laser")
    rc.set_key(path, "modpara.def", "OutputInterval", len(fixture.TIMES))
    taylor = te_run(path, "taylor40", expand=40)
    assert np.ptp(taylor.ss[:, 1]) > 1e-3
    krylov = te_run(path, "krylov", first=0, Dim=20, Tol=1e-12)
    diff = np.linalg.norm(krylov.vector - taylor.vector)
    assert diff < 2 * len(fixture.TIMES) * 1e-12 + ROUND, diff
    np.testing.assert_allclose(krylov.ss, taylor.ss, atol=1e-9, rtol=0)
    print("Hubbard 2x2, Laser file: Krylov against Taylor order 40: {:.1e}".format(diff), flush=True)


def main():
    root = rc.fresh_dir("te_krylov")
    spin = spin_chain(root)
    restart(root, spin)
    unused_file(root, spin)
    other_calctype(root)
    if rc.mpi_size() in (1, 4):
        hub = hubbard_quench(root)
        time_dependent(root, hub)
    else:
        print("Hubbard parts skipped: they need 1 or 4 processes", flush=True)
    print("te_krylov PASS", flush=True)


if __name__ == "__main__":
    main()
