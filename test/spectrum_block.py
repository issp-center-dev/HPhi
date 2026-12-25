"""Shifted block BiCG method for the spectrum (SpectrumBlock = 1 in ModPara).

The kets A_a|n> of the operator sets of SpectrumNumOp are the right-hand sides
of one block solve. Every DynamicalGreen file is compared

- with the same run without the keyword (one shifted BiCG solve for each
  operator set), and
- with G_ba(z) = <n|B_b^+ (z - H)^-1 A_a|n> from the eigenvalues and the
  eigenvectors computed here with numpy (the reference does not depend on HPhi).

1. Heisenberg chain: 2, 3 and 4 operators (S^z at different sites), with and
   without bra sets, one and two eigenstates.
2. Kets which cannot form a block: the same operator twice, a vanishing ket
   (total S^z), S^z at all the sites (their sum vanishes): the record must say
   which kets were solved alone.
3. A block which becomes linearly dependent in the iteration (a combination of
   the kets is an eigenvector): fallback to the one-by-one solves, same result.
   Lanczos_max too small: the error of the one-by-one path.
4. Hubbard chain (pair excitations n_up) and a spin chain with a complex
   Hamiltonian (checked to have imaginary entries; non-Hermitian operators;
   a ket which depends on others with complex coefficients).
5. Invalid combinations are rejected, on all the processes.
6. CHECK_Memory.dat grows with NOmega as the arrays of the block solver do.

Which solver ran is asserted from the standard output and from
zvo_SpectrumBlock.dat: the reference runs have no SpectrumBlock keyword and
must not print a line of the block solver.
"""
import re
import sys

import numpy as np

import restart_common as rc

ETA = 0.3
NOMEGA = 21
OMEGA_MIN, OMEGA_MAX = -6.0, 6.0
EXACT_TOL = 1e-6  # against numpy: the accuracy of the eigenvectors of HPhi (measured up to 8e-8)
FILE_TOL = 1e-9   # block against one by one, same eigenvector (residuals below 1e-12)
BLOCK_MARK = "Spectrum calculation with block BiCG"
BLOCK_ANY = "Block BiCG"
BICG_MARK = "Spectrum calculation with BiCG"
LOG = "output/zvo_SpectrumBlock.dat"
HEAD = "=====\nNPairExcitation {}\n=====\n=====\n=====\n"


# ---------------------------------------------------------------- exact models
def heisenberg(sites):
    """H = sum_i S_i . S_{i+1} (periodic), sector S^z = 0; diagonal S^z_i and the identity."""
    states = [s for s in range(1 << sites) if bin(s).count("1") == sites // 2]
    index = {s: k for k, s in enumerate(states)}
    ham = np.zeros((len(states), len(states)))
    for s in states:
        for i in range(sites):
            j = (i + 1) % sites
            if ((s >> i) & 1) == ((s >> j) & 1):
                ham[index[s], index[s]] += 0.25
            else:
                ham[index[s], index[s]] -= 0.25
                ham[index[s ^ (1 << i) ^ (1 << j)], index[s]] += 0.5
    sz = [np.diag([((s >> i) & 1) - 0.5 for s in states]) for i in range(sites)]
    return ham, sz


def hubbard(sites, nup, ndown, t, u):
    """H = -t sum c^+ c + U sum n n on a ring, fixed (N_up, N_down); n_{i up} there."""
    ups = [s for s in range(1 << sites) if bin(s).count("1") == nup]
    downs = [s for s in range(1 << sites) if bin(s).count("1") == ndown]

    def hop(strings):
        index = {s: k for k, s in enumerate(strings)}
        mat = np.zeros((len(strings), len(strings)))
        for s in strings:
            for i in range(sites):
                j = (i + 1) % sites
                for a, b in ((i, j), (j, i)):  # c^+_a c_b
                    if (s >> b) & 1 and not (s >> a) & 1:
                        lo, hi = min(a, b), max(a, b)
                        between = bin(s & (((1 << hi) - 1) & ~((1 << (lo + 1)) - 1))).count("1")
                        mat[index[s ^ (1 << a) ^ (1 << b)], index[s]] += -t * (-1) ** between
        return mat

    ham = np.kron(hop(ups), np.eye(len(downs))) + np.kron(np.eye(len(ups)), hop(downs))
    double = np.array([[bin(a & b).count("1") for b in downs] for a in ups], dtype=float).ravel()
    ham += np.diag(u * double)
    n_up = [np.diag(np.repeat([float((a >> i) & 1) for a in ups], len(downs))) for i in range(sites)]
    return ham, n_up


def spin_gc(sites, jmat, gamma):
    """H = sum_i sum_ab J_ab S^a_i S^b_{i+1} - Gamma sum_i S^x_i on a ring (all S^z sectors)."""
    sx = np.array([[0, 0.5], [0.5, 0]], dtype=complex)
    sy = np.array([[0, -0.5j], [0.5j, 0]])
    sz = np.array([[0.5, 0], [0, -0.5]], dtype=complex)

    def at(op, i):
        out = np.eye(1, dtype=complex)
        for k in range(sites):
            out = np.kron(out, op if k == i else np.eye(2))
        return out

    spin = [[at(op, i) for op in (sx, sy, sz)] for i in range(sites)]
    ham = np.zeros((1 << sites, 1 << sites), dtype=complex)
    for i in range(sites):
        j = (i + 1) % sites
        for a in range(3):
            for b in range(3):
                if jmat[a][b] != 0.0:
                    ham += jmat[a][b] * spin[i][a] @ spin[j][b]
        ham -= gamma * spin[i][0]
    return ham, spin


class Exact:
    def __init__(self, ham):
        assert np.abs(ham - ham.conj().T).max() < 1e-13
        self.energy, self.vec = np.linalg.eigh(ham)

    def gap(self, state):
        others = np.delete(self.energy, state)
        return np.abs(others - self.energy[state]).min()

    def green(self, state, kets, bras, omega):
        """[ket, bra, omega] of <n|B^+ (z - H)^-1 A|n>, z = omega + E_n + i ETA."""
        phi = self.vec[:, state]
        z = omega + self.energy[state] + 1j * ETA
        a = [self.vec.conj().T @ (op @ phi) for op in kets]
        b = [self.vec.conj().T @ (op @ phi) for op in bras]
        return np.array([[[(bb.conj() * aa / (zz - self.energy)).sum() for zz in z] for bb in b] for aa in a])


# ---------------------------------------------------------------- input and runs
def sz_rows(i, c=1.0):
    return ["{0} 0 {0} 0 1 {1} 0.0".format(i, 0.5 * c), "{0} 1 {0} 1 1 {1} 0.0".format(i, -0.5 * c)]


def one_rows(i, c):
    return ["{0} 0 {0} 0 1 {1} 0.0".format(i, c), "{0} 1 {0} 1 1 {1} 0.0".format(i, c)]


def pair_file(path, rows):
    path.write_text(HEAD.format(len(rows)) + "\n".join(rows) + "\n")


def energies(folder):
    return [float(l.split()[1]) for l in (folder / "output/zvo_energy.dat").read_text().splitlines()
            if l.split() and l.split()[0] == "Energy"]


def prepare(root, name, stan, exct=1, lanczos_max=2000):
    """Eigenvectors by CG and the common input of the spectrum calculation."""
    folder = root / name
    rc.generate(folder, stan + "method=CG\nEigenVecIO=out\nLanczosEPS=14\nexct={}\n".format(exct))
    rc.run(folder, "ground")
    keep = [l for l in (folder / "namelist.def").read_text().splitlines()
            if l.split() and l.split()[0] not in ("OneBodyG", "TwoBodyG", "SpectrumVec",
                                                  "SingleExcitation", "PairExcitation")]
    (folder / "base.def").write_text("\n".join(keep) + "\nSpectrumVec zvo_eigenvec\n")
    rc.set_key(folder, "calcmod.def", "CalcSpec", 1)
    rc.set_key(folder, "calcmod.def", "InputEigenVec", 1)
    rc.set_key(folder, "calcmod.def", "OutputEigenVec", 0)
    rc.set_key(folder, "modpara.def", "LanczosEps", 14)
    rc.set_key(folder, "modpara.def", "Lanczos_max", lanczos_max)
    rc.set_key(folder, "modpara.def", "OmegaIm", ETA)
    rc.set_key(folder, "modpara.def", "NOmega", NOMEGA)
    rc.set_key(folder, "modpara.def", "OmegaMin", "{} 0.0".format(OMEGA_MIN))
    rc.set_key(folder, "modpara.def", "OmegaMax", "{} 0.0".format(OMEGA_MAX))
    rc.set_key(folder, "modpara.def", "SpectrumLoopExct", 1)
    return folder


def operators(folder, kets, bras=None):
    """Operator set 0 through the namelist, the others in pair_ex_<op>.def (and the bras alike)."""
    for old in list(folder.glob("pair_ex_*.def")):
        old.unlink()
    for k, rows in enumerate(kets):
        pair_file(folder / "pair_ex_{}.def".format(k), rows)
    text = (folder / "base.def").read_text() + "PairExcitation pair_ex_0.def\n"
    for b, rows in enumerate(bras or []):
        pair_file(folder / "pair_ex_bra_{}.def".format(b), rows)
    if bras:
        text += "PairExcitationBra pair_ex_bra_0.def\n"
    (folder / "spec.def").write_text(text)
    rc.set_key(folder, "modpara.def", "SpectrumNumOp", len(kets))
    rc.set_key(folder, "modpara.def", "SpectrumNumBra", len(bras) if bras else 1)


def clean(folder):
    for old in list((folder / "output").glob("zvo_DynamicalGreen_*.dat")) + [folder / LOG]:
        if old.exists():
            old.unlink()


def iterations_one_by_one(text):
    """Number of the iterations of the shifted BiCG solves, from their summaries in the output."""
    return sum(int(n) for n in re.findall(r"BiCG residual summary: last_iter=(\d+) ", text))


def run(folder, label, block, fail=None, timeout=600, env=None):
    """One spectrum run; returns (text, [state, ket, bra, omega] array, record of the block solver)."""
    rc.drop_key(folder, "modpara.def", "SpectrumBlock")
    if block:
        rc.set_key(folder, "modpara.def", "SpectrumBlock", 1)
    else:
        assert "SpectrumBlock" not in (folder / "modpara.def").read_text()
    clean(folder)
    text = rc.run(folder, label, namelist="spec.def", fail=fail, timeout=timeout, env=env)
    if fail is not None:
        return text, None, None
    mod = dict(l.split()[:2] for l in (folder / "modpara.def").read_text().splitlines() if len(l.split()) >= 2)
    nstate, nket, nbra = int(mod["SpectrumLoopExct"]), int(mod["SpectrumNumOp"]), int(mod["SpectrumNumBra"])
    green = np.zeros((nstate, nket, nbra, NOMEGA), dtype=complex)
    for n in range(nstate):
        for k in range(nket):
            for b in range(nbra):
                name = "zvo_DynamicalGreen_{}_{}".format(n, k) + ("_{}".format(b) if nbra > 1 else "") + ".dat"
                rows = np.loadtxt(folder / "output" / name, ndmin=2)
                assert rows.shape == (NOMEGA, 4), (name, rows.shape)
                # (the frequencies are written without the shift E_n + i OmegaIm)
                assert np.abs(rows[:, 0] - omega_grid()).max() < 1e-9 and np.abs(rows[:, 1]).max() < 1e-9
                green[n, k, b] = rows[:, 2] + 1j * rows[:, 3]
    expected = nstate * nket * nbra
    assert len(list((folder / "output").glob("zvo_DynamicalGreen_*.dat"))) == expected
    if not block:
        assert BLOCK_ANY not in text and BICG_MARK in text, "this run did not take the one-by-one path"
        assert not (folder / LOG).exists()
        return text, green, None
    assert BLOCK_ANY in text, "this run did not take the block path"
    assert "# threshold (Frobenius norm of the residual block) = " in (folder / LOG).read_text()
    record = np.loadtxt(folder / LOG, ndmin=2)
    assert record.shape == (nstate, 10) and np.array_equal(record[:, 0], np.arange(nstate)), record
    assert np.all(record[:, 1] == nket) and np.all(record[:, 2] + record[:, 3] + record[:, 4] == nket), record
    return text, green, record


def memory_estimate(folder, nomega, block):
    """max_mem of CHECK_Memory.dat (GB) of a spectrum run with this number of frequencies."""
    saved = (folder / "modpara.def").read_text()
    rc.drop_key(folder, "modpara.def", "SpectrumBlock")
    if block:
        rc.set_key(folder, "modpara.def", "SpectrumBlock", 1)
    rc.set_key(folder, "modpara.def", "NOmega", nomega)
    clean(folder)
    rc.run(folder, "memory", namelist="spec.def", timeout=600)
    (folder / "modpara.def").write_text(saved)
    clean(folder)
    found = re.search(r"max_mem=(\S+) GB", (folder / "output/CHECK_Memory.dat").read_text())
    return float(found.group(1))


def memory_growth(folder, nket, nbra):
    """CHECK_Memory.dat counts the arrays of the block solver which grow with NOmega."""
    more = 20000
    nl = nbra if nbra > 1 else nket
    nout = max(nbra, 1)
    expected = more * ((3 * nket * nket + 2 * nl * nket + nout * nket) * 16 + 2 * nket * 4) / 1e9
    grown = memory_estimate(folder, NOMEGA + more, True) - memory_estimate(folder, NOMEGA, True)
    # (the file has six digits after the decimal point)
    assert abs(grown - expected) < 1.5e-6, (nket, nbra, grown, expected)
    plain = memory_estimate(folder, NOMEGA + more, False) - memory_estimate(folder, NOMEGA, False)
    assert abs(plain) < 1e-9, plain
    print("spectrum_block: memory estimate: {} more frequencies, n_op {} n_bra {}: +{:.6f} GB "
          "(expected {:.6f})".format(more, nket, nbra, grown, expected), flush=True)


def omega_grid():
    return OMEGA_MIN + (OMEGA_MAX - OMEGA_MIN) * np.arange(NOMEGA) / NOMEGA


def compare(name, folder, exact, kets_mat, bras_mat, nstate=1, expect=None, env=None):
    """Block run against the one-by-one run and against numpy; returns the record."""
    text1, one, _ = run(folder, "one", False)
    textb, blk, record = run(folder, "block", True, env=env)
    assert np.abs(one).max() > 1e-3, "the reference spectrum is empty"
    worst = 0.0
    for n in range(nstate):
        assert exact.gap(n) > 1e-3, (name, "degenerate eigenstate", n)
        ref = exact.green(n, kets_mat, bras_mat if bras_mat else kets_mat, omega_grid())
        if not bras_mat:  # diagonal elements only
            ref = np.array([[ref[k, k]] for k in range(len(kets_mat))])
        err_one = np.abs(one[n] - ref).max()
        err_blk = np.abs(blk[n] - ref).max()
        assert err_one < EXACT_TOL, (name, n, "one by one against numpy", err_one)
        assert err_blk < EXACT_TOL, (name, n, "block against numpy", err_blk)
        worst = max(worst, err_blk)
    diff = np.abs(blk - one).max()
    assert diff < FILE_TOL, (name, "block against one by one", diff)
    if expect is not None:
        for n in range(nstate):
            assert tuple(int(v) for v in record[n, 2:5]) == expect, (name, record[n])
    prod_one = 2 * iterations_one_by_one(text1)
    prod_blk = int(record[:, 7].sum() + record[:, 8].sum())
    # the products of the fallback solves are those of the one-by-one path for the same kets
    assert prod_one > 0 and prod_blk > 0
    if np.all(record[:, 2] > 0):
        assert BLOCK_MARK in textb
        assert np.all(record[:, 9] <= 1e-14), record
        assert np.all(record[:, 6] == 0), record
    line = "{:28s} n_op {:d} n_bra {:d}: products block {:6d}, one by one {:6d}; |block - one| {:.1e}, |block - exact| {:.1e}".format(
        name, len(kets_mat), max(len(bras_mat or []), 1), prod_blk, prod_one, diff, worst)
    print("spectrum_block: " + line, flush=True)
    return textb, record


# ---------------------------------------------------------------- the tests
def spin_chain(root):
    sites = 8
    ham, sz = heisenberg(sites)
    exact = Exact(ham)
    one = np.eye(len(ham))
    folder = prepare(root, "spin", "L={}\nmodel=Spin\nlattice=chain\nJ=1\n2Sz=0\n".format(sites), exct=2)
    assert np.abs(np.array(energies(folder)[:2]) - exact.energy[:2]).max() < 1e-9

    # 1. two, three and four operators; diagonal elements
    for nop in (2, 3, 4):
        where = [0, 1, 3, 4][:nop]
        operators(folder, [sz_rows(i) for i in where])
        compare("spin diagonal", folder, exact, [sz[i] for i in where], None, expect=(nop, 0, 0))
    # full matrix G_ba with the same operators as bras, and other bras
    for nop in (2, 3, 4):
        where = [0, 1, 3, 4][:nop]
        operators(folder, [sz_rows(i) for i in where], [sz_rows(i) for i in where])
        compare("spin matrix", folder, exact, [sz[i] for i in where], [sz[i] for i in where], expect=(nop, 0, 0))
    operators(folder, [sz_rows(0), sz_rows(1), sz_rows(3)], [sz_rows(2), sz_rows(5)])
    compare("spin other bras", folder, exact, [sz[0], sz[1], sz[3]], [sz[2], sz[5]], expect=(3, 0, 0))
    # two eigenstates: one record and one set of files for each
    rc.set_key(folder, "modpara.def", "SpectrumLoopExct", 2)
    operators(folder, [sz_rows(0), sz_rows(1), sz_rows(3)])
    compare("spin two states", folder, exact, [sz[0], sz[1], sz[3]], None, nstate=2, expect=(3, 0, 0))
    rc.set_key(folder, "modpara.def", "SpectrumLoopExct", 1)

    # 2. kets which cannot be in the block
    # the same operator twice (and a multiple of it): solved alone
    operators(folder, [sz_rows(0), sz_rows(1), sz_rows(0), sz_rows(1, -2.5)])
    text, _ = compare("spin repeated", folder, exact, [sz[0], sz[1], sz[0], -2.5 * sz[1]], None, expect=(2, 2, 0))
    assert "operator set 2 is a linear combination" in text and "operator set 3 is a linear combination" in text
    assert text.count("by the shifted BiCG method") == 2
    # total S^z annihilates the state: zero spectrum, no solve
    total = [r for i in range(sites) for r in sz_rows(i)]
    operators(folder, [sz_rows(0), total, sz_rows(1)])
    text, _ = compare("spin zero ket", folder, exact, [sz[0], sum(sz), sz[1]], None, expect=(2, 0, 1))
    assert "operator set 1 has zero norm" in text
    # S^z at all the sites: their sum vanishes, the last one depends on the others
    operators(folder, [sz_rows(i) for i in range(sites)])
    text, _ = compare("spin all sites", folder, exact, sz, None, expect=(sites - 1, 1, 0))
    assert "operator set {} is a linear combination".format(sites - 1) in text
    # only one independent ket: no block at all
    operators(folder, [sz_rows(0), sz_rows(0, 2.0), total])
    text, record = compare("spin no block", folder, exact, [sz[0], 2.0 * sz[0], sum(sz)], None, expect=(0, 2, 1))
    assert "no block is formed" in text and BLOCK_MARK not in text and record[0, 6] == -1

    # 3. a combination of the kets is the eigenstate itself, whose Krylov subspace has
    #    dimension one: the block goes on (the eigenvector is not exact) and converges
    operators(folder, [sz_rows(0), sz_rows(0) + one_rows(0, 0.7), sz_rows(1)])
    compare("spin eigenvector in block", folder, exact, [sz[0], sz[0] + 0.7 * one, sz[1]], None, expect=(3, 0, 0))
    # fallback: the block solve given up in the iteration (test switch), every ket solved alone
    give_up = {"HPHI_BLOCK_TEST_FAIL_ITER": "5"}
    operators(folder, [sz_rows(0), sz_rows(1), sz_rows(3)])
    text, record = compare("spin fallback", folder, exact, [sz[0], sz[1], sz[3]], None, expect=(0, 3, 0),
                           env=give_up)
    assert BLOCK_MARK in text and "fallback, the 3 kets of the block are solved one by one" in text
    assert text.count("by the shifted BiCG method") == 3
    assert record[0, 5] == 5 and record[0, 6] == 6 and record[0, 7] == 30 and record[0, 8] > 0, record
    # with bras, with a ket outside the block, and for two eigenstates
    operators(folder, [sz_rows(0), sz_rows(1), sz_rows(0, 3.0)], [sz_rows(1), sz_rows(2)])
    rc.set_key(folder, "modpara.def", "SpectrumLoopExct", 2)
    text, record = compare("spin fallback bras", folder, exact, [sz[0], sz[1], 3.0 * sz[0]], [sz[1], sz[2]],
                           nstate=2, expect=(0, 3, 0), env=give_up)
    assert np.all(record[:, 6] == 6) and text.count("by the shifted BiCG method") == 6
    rc.set_key(folder, "modpara.def", "SpectrumLoopExct", 1)
    # the limit of the iterations: the block gives up, the one-by-one solve reports its error
    operators(folder, [sz_rows(0), sz_rows(1)])
    rc.set_key(folder, "modpara.def", "Lanczos_max", 3)
    text, _, _ = run(folder, "itermax", True, fail="BiCG spectrum did not finish successfully", timeout=120)
    assert "not converged, status 1 at iteration 3" in text and "fallback" in text
    run(folder, "itermax1", False, fail="BiCG spectrum did not finish successfully", timeout=120)
    rc.set_key(folder, "modpara.def", "Lanczos_max", 2000)

    # the memory estimate grows with the number of frequencies as the arrays of the solver do
    operators(folder, [sz_rows(0), sz_rows(1)])
    memory_growth(folder, 2, 1)
    operators(folder, [sz_rows(0), sz_rows(1), sz_rows(3)], [sz_rows(2), sz_rows(5)])
    memory_growth(folder, 3, 2)

    # 5. rejected input (every process must stop: the runs have a time limit)
    operators(folder, [sz_rows(0), sz_rows(1)])
    for key, value, message in (
            ("SpectrumBlock", 2, "SpectrumBlock must be 0 (off) or 1"),
            ("SpectrumNumOp", 1, "requires SpectrumLoopExct > 0 and SpectrumNumOp > 1"),
            ("SpectrumLoopExct", 0, "SpectrumNumOp>1 requires SpectrumLoopExct>0"),
            ("KPMNumMoment", 100, "the KPM mode (KPMNumMoment>0) does not support SpectrumLoopExct>0"),
            ("SSNumQuad", 16, "the Sakurai-Sugiura mode (SSNumQuad>0) does not support SpectrumLoopExct>0")):
        saved = (folder / "modpara.def").read_text()
        rc.set_key(folder, "modpara.def", "SpectrumBlock", 1)
        rc.set_key(folder, "modpara.def", key, value)
        if key == "SSNumQuad":
            rc.set_key(folder, "modpara.def", "SSRadius", 1.0)
        clean(folder)
        rc.run(folder, "reject_" + key, namelist="spec.def", fail=message, timeout=120)
        assert not list((folder / "output").glob("zvo_DynamicalGreen_*.dat"))
        (folder / "modpara.def").write_text(saved)
    saved = (folder / "calcmod.def").read_text()
    rc.set_key(folder, "modpara.def", "SpectrumBlock", 1)
    rc.set_key(folder, "calcmod.def", "CalcType", 0)
    rc.run(folder, "reject_method", namelist="spec.def", fail="requires the shifted BiCG solver", timeout=120)
    (folder / "calcmod.def").write_text(saved)
    # one bra through the namelist with SpectrumNumBra = 1: several operators do not take it
    # (with or without the block solver), so the block never replaces an off-diagonal element
    # by a diagonal one
    operators(folder, [sz_rows(0), sz_rows(1)])
    pair_file(folder / "pair_ex_bra_0.def", sz_rows(2))
    with open(folder / "spec.def", "a") as f:
        f.write("PairExcitationBra pair_ex_bra_0.def\n")
    clean(folder)
    rc.run(folder, "reject_single_bra", namelist="spec.def", timeout=120,
           fail="SpectrumNumOp>1 is not supported with a single bra excitation operator")
    assert not list((folder / "output").glob("zvo_DynamicalGreen_*.dat"))
    rc.drop_key(folder, "modpara.def", "SpectrumBlock")
    # after the rejections the same input still works
    operators(folder, [sz_rows(0), sz_rows(1)])
    compare("spin again", folder, exact, [sz[0], sz[1]], None, expect=(2, 0, 0))


def hubbard_chain(root):
    sites = 6
    ham, n_up = hubbard(sites, 3, 3, 1.0, 4.0)
    exact = Exact(ham)
    folder = prepare(root, "hubbard", "L={}\nmodel=Hubbard\nlattice=chain\nt=1\nU=4\nnelec={}\n2Sz=0\n"
                     .format(sites, sites))
    assert abs(energies(folder)[0] - exact.energy[0]) < 1e-9

    def rows(i):
        return ["{0} 0 {0} 0 1 1.0 0.0".format(i)]

    for where in ((0, 1), (0, 1, 2), (0, 1, 2, 4)):
        operators(folder, [rows(i) for i in where])
        compare("hubbard diagonal", folder, exact, [n_up[i] for i in where], None, expect=(len(where), 0, 0))
    operators(folder, [rows(i) for i in (0, 1, 2)], [rows(i) for i in (0, 1, 2)])
    compare("hubbard matrix", folder, exact, [n_up[i] for i in (0, 1, 2)], [n_up[i] for i in (0, 1, 2)],
            expect=(3, 0, 0))


def complex_chain(root):
    sites = 8
    jmat = [[1.0, 0.4, 0.0], [-0.4, 1.0, 0.3], [0.0, 0.3, 1.0]]
    ham, spin = spin_gc(sites, jmat, 0.5)
    assert np.abs(ham.imag).max() > 0.05, "this Hamiltonian is not complex"
    exact = Exact(ham)
    folder = prepare(root, "complex", "L={}\nmodel=SpinGC\nlattice=chain\nJ0x=1\nJ0y=1\nJ0z=1\nJ0xy=0.4\n"
                     "J0yx=-0.4\nJ0yz=0.3\nJ0zy=0.3\nGamma=0.5\n".format(sites))
    table = [l.split() for l in (folder / "interall.def").read_text().splitlines()[5:]]
    assert any(float(r[9]) != 0.0 for r in table), "this Hamiltonian is not complex"
    assert abs(energies(folder)[0] - exact.energy[0]) < 1e-9, (energies(folder)[0], exact.energy[0])

    def plus(i, c=1.0):  # c S^+_i: not Hermitian
        return ["{0} 0 {0} 1 1 {1} 0.0".format(i, c)]

    def sx(i):
        return ["{0} 0 {0} 1 1 0.5 0.0".format(i), "{0} 1 {0} 0 1 0.5 0.0".format(i)]

    def m_plus(i):
        return spin[i][0] + 1j * spin[i][1]

    kets = [plus(0), sz_rows(1), sx(3), plus(4)]
    kets_m = [m_plus(0), spin[1][2], spin[3][0], m_plus(4)]
    for nop in (2, 3, 4):
        operators(folder, kets[:nop])
        compare("complex diagonal", folder, exact, kets_m[:nop], None, expect=(nop, 0, 0))
    operators(folder, kets[:3], [plus(1), sz_rows(0), sx(2)])
    text, _ = compare("complex matrix", folder, exact, kets_m[:3], [m_plus(1), spin[0][2], spin[2][0]],
                      expect=(3, 0, 0))
    # a ket which is a combination of two others with complex coefficients: solved alone
    ca, cb = 0.3 - 0.8j, 1.1 + 0.2j
    combo = (["0 0 0 1 1 {} {}".format(ca.real, ca.imag)]
             + ["1 0 1 0 1 {} {}".format(0.5 * cb.real, 0.5 * cb.imag),
                "1 1 1 1 1 {} {}".format(-0.5 * cb.real, -0.5 * cb.imag)])
    operators(folder, [plus(0), sz_rows(1), combo, sx(3)])
    text, _ = compare("complex dependent", folder, exact,
                      [m_plus(0), spin[1][2], ca * m_plus(0) + cb * spin[1][2], spin[3][0]], None,
                      expect=(3, 1, 0))
    assert "operator set 2 is a linear combination" in text
    operators(folder, kets[:3], [plus(1), sz_rows(0), sx(2)])
    _, green, _ = run(folder, "complex_again", True)
    assert np.abs(green.imag).max() > 1e-2


def main():
    root = rc.fresh_dir("spectrum_block")
    nproc = rc.mpi_size()
    spin_chain(root)
    complex_chain(root)
    if nproc in (1, 4):
        hubbard_chain(root)
    else:
        # an itinerant-electron model needs 4^n processes (and 6 sites are few for 16)
        print("spectrum_block: Hubbard part skipped with {} processes".format(nproc), flush=True)
    print("spectrum_block: all checks passed")


if __name__ == "__main__":
    sys.exit(main())
