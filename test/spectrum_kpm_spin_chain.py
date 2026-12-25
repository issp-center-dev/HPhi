"""Kernel polynomial method for the spectrum (KPMNumMoment > 0 in ModPara).

8-site Heisenberg chain, ground state |0>, A = S^z at site 0, B = S^z at site 1.
The exact eigenvalues E_n and weights are computed here with numpy, so that
the reference does not depend on HPhi:
  G_BA(z) = <0|B (z - H)^-1 A|0>,  mu_n = <0|B T_n((H - b) / a) A|0>.

1. The Chebyshev moments in KPMMoments.dat are the exact ones (diagonal case
   with an even and with an odd number of moments, and with a bra operator).
   The reference runs are checked to have taken the BiCG path and the others
   the KPM path (a KPM keyword left in modpara.def would compare KPM with itself).
2. Without a kernel and with enough moments the Green's function is the exact
   one at z = omega + E_0 + i OmegaIm, and it agrees with the shifted BiCG
   method of HPhi.
3. With the Jackson and the Lorentz kernel it is the kernel-damped Chebyshev
   series of the exact moments (evaluated here independently).
4. CalcSpec = 2 recomputes the spectrum from the saved moments (other grid,
   other kernel, fewer moments) without a product with the Hamiltonian; a
   damaged file of the moments is refused as a whole, a file with CRLF line
   ends is read. A vanishing excited state saves zero moments.
5. The automatic estimate of the spectral bounds contains the spectrum, and a
   too narrow interval given by hand stops the calculation with a message
   (on all the processes: the test would hang otherwise).
6. Invalid or unsupported input is rejected; a failure to write is an error.
7. Other models against the BiCG method: Hubbard chain with a single
   excitation, spin chain without S^z conservation, complex Hamiltonian.
"""
import os
from pathlib import Path
import sys
import time

import numpy as np

import restart_common as rc

SITES = 8
STAN = "L={}\nmodel=Spin\nlattice=chain\nJ=1\n2Sz=0\n".format(SITES)
PAIR = ("=====\nNPairExcitation 2\n=====\n=====\n=====\n"
        "{0} 0 {0} 0 1 0.5 0.0\n{0} 1 {0} 1 1 -0.5 0.0\n")
KPM_KEYS = ("KPMNumMoment", "KPMKernel", "KPMLambda", "KPMEmin", "KPMEmax", "KPMMargin")
ETA = 0.2
EXACT_TOL = 2e-7  # against the numbers of numpy (measured 1e-8: the accuracy of the ground state)
FILE_TOL = 1e-9   # between two results of HPhi from the same ground state (measured below 1e-10)
MOMENTS = "output/zvo_KPMMoments.dat"
KPM_MARK = "Spectrum calculation with the kernel polynomial method"
BICG_MARK = "BiCG residual summary"
GREEN = "output/zvo_DynamicalGreen.dat"


def heisenberg(sites):
    """H = sum_i S_i . S_{i+1} (periodic) in the sector S^z = 0; S^z_0 and S^z_1 there."""
    states = [s for s in range(1 << sites) if bin(s).count("1") == sites // 2]
    index = {s: k for k, s in enumerate(states)}
    ham = np.zeros((len(states), len(states)))
    for s in states:
        for i in range(sites):
            j = (i + 1) % sites
            bi, bj = (s >> i) & 1, (s >> j) & 1
            if bi == bj:
                ham[index[s], index[s]] += 0.25
            else:
                ham[index[s], index[s]] -= 0.25
                ham[index[s ^ (1 << i) ^ (1 << j)], index[s]] += 0.5
    sz = [np.array([((s >> i) & 1) - 0.5 for s in states]) for i in (0, 1)]
    return ham, sz


class Exact:
    def __init__(self):
        ham, sz = heisenberg(SITES)
        self.energy, vec = np.linalg.eigh(ham)
        ground = vec[:, 0]
        assert self.energy[1] - self.energy[0] > 0.1  # non-degenerate ground state
        ket = vec.T @ (sz[0] * ground)
        bra = vec.T @ (sz[1] * ground)
        self.weight = {False: ket * ket, True: bra * ket}
        self.e0 = self.energy[0]

    def moments(self, nmom, emin, emax, margin, offdiag=False):
        a = 0.5 * (emax - emin) * (1.0 + margin)
        b = 0.5 * (emax + emin)
        theta = np.arccos((self.energy - b) / a)
        return np.cos(np.outer(np.arange(nmom), theta)) @ self.weight[offdiag]

    def green(self, z, offdiag=False):
        return (self.weight[offdiag][None, :] / (z[:, None] - self.energy[None, :])).sum(axis=1)


def kernel_factors(nmom, kernel, lam=4.0):
    n = np.arange(nmom)
    if kernel == 0:
        return np.ones(nmom)
    if kernel == 1:
        q = np.pi / (nmom + 1)
        return ((nmom - n + 1) * np.cos(q * n) + np.sin(q * n) / np.tan(q)) / (nmom + 1)
    return np.sinh(lam * (1.0 - n / nmom)) / np.sinh(lam)


def kpm_green(mu, z, emin, emax, margin, kernel, lam=4.0):
    """G(z) = sum_n g_n mu_n (2 - delta_n0) w^n / (a s), w = zeta - s, s = sqrt(zeta^2 - 1)."""
    a = 0.5 * (emax - emin) * (1.0 + margin)
    b = 0.5 * (emax + emin)
    zeta = (z - b) / a
    s = np.sqrt(zeta - 1.0) * np.sqrt(zeta + 1.0)
    w = zeta - s
    coef = kernel_factors(len(mu), kernel, lam) * mu * np.where(np.arange(len(mu)) == 0, 1.0, 2.0)
    return (coef[None, :] * w[:, None] ** np.arange(len(mu))[None, :]).sum(axis=1) / (a * s)


def read_moments(folder):
    path = folder / MOMENTS
    head = {}
    for line in path.read_text().splitlines():
        word = line.split()
        if word and word[0] in ("KPMNumMoment", "KPMEmin", "KPMEmax", "KPMMargin", "OffDiagonal"):
            head[word[0]] = float(word[1])
    rows = np.array([[float(x) for x in line.split()] for line in path.read_text().splitlines()
                     if line.split() and line.split()[0].isdigit()])
    assert rows.shape == (int(head["KPMNumMoment"]), 3), (rows.shape, head)
    assert np.array_equal(rows[:, 0], np.arange(len(rows)))
    return head, rows[:, 1] + 1j * rows[:, 2]


def read_green(folder):
    rows = np.loadtxt(folder / GREEN, ndmin=2)
    return rows[:, 0] + 1j * rows[:, 1], rows[:, 2] + 1j * rows[:, 3]


def kpm_run(folder, label, nmom, fail=None, namelist="spec.def", timeout=300, **keys):
    for key in KPM_KEYS:
        rc.drop_key(folder, "modpara.def", key)
    if nmom is not None:
        rc.set_key(folder, "modpara.def", "KPMNumMoment", nmom)
    for key, value in keys.items():
        rc.set_key(folder, "modpara.def", key, value)
    green = folder / GREEN
    if green.is_file():
        green.unlink()
    text = rc.run(folder, label, namelist=namelist, fail=fail, timeout=timeout)
    if fail is not None:
        assert not green.exists(), "a failed run must not write a spectrum"
    else:
        assert KPM_MARK in text and BICG_MARK not in text, "this run did not take the KPM path"
    return text


def kpm_run_zero(folder, label, nmom, namelist="speczero.def", **keys):
    """KPM run with the operator which annihilates the ground state (no recursion is done)."""
    for key in KPM_KEYS:
        rc.drop_key(folder, "modpara.def", key)
    rc.set_key(folder, "modpara.def", "KPMNumMoment", nmom)
    for key, value in keys.items():
        rc.set_key(folder, "modpara.def", key, value)
    green = folder / GREEN
    if green.is_file():
        green.unlink()
    return rc.run(folder, label, namelist=namelist, timeout=300)


def bicg_run(folder, label, namelist="spec.def"):
    """Reference run with the shifted BiCG method: no KPM keyword may be left in modpara.def."""
    for key in KPM_KEYS:
        rc.drop_key(folder, "modpara.def", key)
    assert "KPM" not in (folder / "modpara.def").read_text()
    green = folder / GREEN
    if green.is_file():
        green.unlink()
    text = rc.run(folder, label, namelist=namelist, timeout=300)
    assert BICG_MARK in text and KPM_MARK not in text, "this run did not take the BiCG path"
    return text


def spec_files(folder, vec="zvo_eigenvec_0"):
    base = ("ModPara modpara.def\nLocSpin locspn.def\nTrans trans.def\nCoulombInter coulombinter.def\n"
            "Hund hund.def\nExchange exchange.def\nCalcMod calcmod.def\nSpectrumVec " + vec + "\n")
    (folder / "pair.def").write_text(PAIR.format(0))
    (folder / "pairbra.def").write_text(PAIR.format(1))
    (folder / "spec.def").write_text(base + "PairExcitation pair.def\n")
    # total S^z: annihilates every state of the sector S^z = 0
    (folder / "pairzero.def").write_text(
        "=====\nNPairExcitation {}\n=====\n=====\n=====\n".format(2 * SITES)
        + "".join("{0} 0 {0} 0 1 0.5 0.0\n{0} 1 {0} 1 1 -0.5 0.0\n".format(i) for i in range(SITES)))
    (folder / "speczero.def").write_text(base + "PairExcitation pairzero.def\n")
    (folder / "speczerobra.def").write_text(base + "PairExcitation pairzero.def\nPairExcitationBra pairbra.def\n")
    (folder / "specbra.def").write_text(base + "PairExcitation pair.def\nPairExcitationBra pairbra.def\n")


def prepare(root, name):
    """Ground state by CG and the input of the spectrum calculation."""
    folder = root / name
    rc.generate(folder, STAN + "method=CG\nEigenVecIO=out\nLanczosEPS=14\n")
    rc.run(folder, "ground")
    spec_files(folder)
    rc.set_key(folder, "calcmod.def", "CalcSpec", 1)
    rc.set_key(folder, "calcmod.def", "InputEigenVec", 1)
    rc.set_key(folder, "calcmod.def", "OutputEigenVec", 0)
    return folder


def grid(folder, e0, eta=ETA, nomega=41, lo=-1.0, hi=7.0):
    rc.set_key(folder, "modpara.def", "OmegaOrg", "{:.16e} 0.0".format(e0))
    rc.set_key(folder, "modpara.def", "OmegaIm", eta)
    rc.set_key(folder, "modpara.def", "NOmega", nomega)
    rc.set_key(folder, "modpara.def", "OmegaMin", "{} 0.0".format(lo))
    rc.set_key(folder, "modpara.def", "OmegaMax", "{} 0.0".format(hi))


def against_bicg(root, name, stan, operators, nmom, tol, eta=0.3, bra=None):
    """KPM without a kernel against the shifted BiCG method of HPhi for another model.

    The interval is the automatic one; a second run with the same interval
    given by hand must give the same numbers.
    """
    folder = root / name
    rc.generate(folder, stan + "method=CG\nEigenVecIO=out\nLanczosEPS=14\n")
    rc.run(folder, "ground")
    energy = float([l for l in (folder / "output/zvo_energy.dat").read_text().splitlines()
                    if l.split() and l.split()[0] == "Energy"][0].split()[1])
    kind, text = operators
    (folder / "ex.def").write_text(text)
    keep = [l for l in (folder / "namelist.def").read_text().splitlines()
            if l.split() and l.split()[0] not in ("OneBodyG", "TwoBodyG", "SpectrumVec",
                                                  "SingleExcitation", "PairExcitation")]
    (folder / "spec.def").write_text("\n".join(keep) + "\n{} ex.def\nSpectrumVec zvo_eigenvec_0\n".format(kind))
    rc.set_key(folder, "calcmod.def", "CalcSpec", 1)
    rc.set_key(folder, "calcmod.def", "InputEigenVec", 1)
    rc.set_key(folder, "calcmod.def", "OutputEigenVec", 0)
    rc.set_key(folder, "modpara.def", "LanczosEps", 14)
    rc.set_key(folder, "modpara.def", "Lanczos_max", 2000)
    grid(folder, energy, eta=eta, nomega=31, lo=-12.0, hi=12.0)
    text = kpm_run(folder, "auto", nmom, KPMKernel=0)
    assert "Spectral bounds estimated" in text
    head, _ = read_moments(folder)
    emin, emax = head["KPMEmin"], head["KPMEmax"]
    grid(folder, energy, eta=eta, nomega=31, lo=emin - energy - 1.0, hi=emax - energy + 1.0)
    bicg_run(folder, "bicg")
    _, bicg = read_green(folder)
    assert np.abs(bicg).max() > 1e-2, "the reference spectrum is empty"
    assert np.abs(bicg.imag).max() > 1e-2
    kpm_run(folder, "kpm", nmom, KPMKernel=0, KPMEmin=repr(emin), KPMEmax=repr(emax))
    _, kpm = read_green(folder)
    err = np.abs(kpm - bicg).max()
    assert err < tol, (name, err)
    # the comparison is sensitive: with 100 moments the series has not converged
    kpm_run(folder, "kpm100", 100, KPMKernel=0, KPMEmin=repr(emin), KPMEmax=repr(emax))
    low = np.abs(read_green(folder)[1] - bicg).max()
    assert low > 1e-6, (name, low)
    # the automatic interval again, now on the same grid as the reference
    kpm_run(folder, "auto2", nmom, KPMKernel=0)
    _, auto = read_green(folder)
    assert np.abs(auto - bicg).max() < tol, (name, np.abs(auto - bicg).max())
    if bra is not None:
        # off-diagonal function with a non-Hermitian bra operator: conjugation of the bra
        (folder / "exbra.def").write_text(bra[1])
        (folder / "specbra.def").write_text((folder / "spec.def").read_text() + "{} exbra.def\n".format(bra[0]))
        bicg_run(folder, "bicgbra", namelist="specbra.def")
        _, bicg_bra = read_green(folder)
        assert np.abs(bicg_bra - bicg).max() > 1e-2
        kpm_run(folder, "kpmbra", nmom, namelist="specbra.def", KPMKernel=0, KPMEmin=repr(emin), KPMEmax=repr(emax))
        _, kpm = read_green(folder)
        errbra = np.abs(kpm - bicg_bra).max()
        assert errbra < tol, (name, errbra)
        print("spectrum_kpm_spin_chain: {}: with a bra operator, |KPM - BiCG| = {:.1e}".format(name, errbra), flush=True)
    return (low, err), (emin, emax), np.abs(bicg).max()


def main():
    size = rc.mpi_size()
    if size & (size - 1) != 0:
        # (the test is registered with this condition in CMakeLists.txt as well)
        print("Skipping: S = 1/2 models need 2^n processes, not {}".format(size), flush=True)
        return 77
    root = rc.fresh_dir("spectrum_kpm_spin_chain")
    exact = Exact()
    emin, emax, margin = exact.energy[0] - 0.3, exact.energy[-1] + 0.3, 0.01
    bounds = dict(KPMEmin=emin, KPMEmax=emax)

    cg = prepare(root, "cg8")
    energy = float([l for l in (cg / "output/zvo_energy.dat").read_text().splitlines()
                    if l.split() and l.split()[0] == "Energy"][0].split()[1])
    assert abs(energy - exact.e0) < 1e-8, (energy, exact.e0)  # the same Hamiltonian
    # Reject an invalid grid before loading a vector or overwriting either output.
    # This parser check needs no MPI launcher, even in a multi-rank test.
    rc.set_key(cg, "modpara.def", "KPMNumMoment", 8)
    for i, value in enumerate(("0", "-1", "0.5", "3.5", "nan", "inf", "2147483647", "1e100")):
        rc.set_key(cg, "modpara.def", "NOmega", value)
        rc.run(cg, "bad_grid_{}".format(i), namelist="spec.def", mpi=False,
               fail="NOmega must be a positive integer")
        assert not (cg / GREEN).exists() and not (cg / MOMENTS).exists()
    rc.drop_key(cg, "modpara.def", "KPMNumMoment")
    rc.set_key(cg, "modpara.def", "NOmega", "0.5")
    rc.run(cg, "bad_bicg_grid", namelist="spec.def", mpi=False,
           fail="NOmega must be a positive integer")
    assert not (cg / GREEN).exists()
    grid(cg, exact.e0)
    rc.set_key(cg, "modpara.def", "LanczosEps", 14)

    # reference of HPhi itself: the shifted BiCG method on the same grid
    bicg_run(cg, "bicg")
    omega, bicg = read_green(cg)
    z = omega.real + exact.e0 + 1j * ETA
    assert np.allclose(omega.imag, 0.0)  # the columns are omega - OmegaOrg, complex
    # (the ground state of HPhi is accurate to about 1e-8: this limits every
    #  comparison with the numbers computed here; the file has 10 decimals)
    assert np.abs(bicg - exact.green(z)).max() < EXACT_TOL, np.abs(bicg - exact.green(z)).max()

    # 1.-2. no kernel, enough moments (even number: two moments from each product)
    text = kpm_run(cg, "none", 600, KPMKernel=0, **bounds)
    assert "two moments from each product, 300 products" in text
    head, mu = read_moments(cg)
    assert head == dict(KPMNumMoment=600, KPMEmin=emin, KPMEmax=emax, KPMMargin=margin, OffDiagonal=0), head
    mu_exact = exact.moments(600, emin, emax, margin)
    assert np.abs(mu - mu_exact).max() < EXACT_TOL, np.abs(mu - mu_exact).max()
    assert np.abs(mu.imag).max() < 1e-14  # real up to rounding
    assert abs(mu[0] - 0.25) < 1e-13  # <0|S^z_0 S^z_0|0> = 1/4
    mu_none = mu
    omega_k, kpm = read_green(cg)
    assert np.array_equal(omega_k, omega)
    assert np.abs(kpm - exact.green(z)).max() < EXACT_TOL, np.abs(kpm - exact.green(z)).max()
    assert np.abs(kpm - bicg).max() < FILE_TOL, np.abs(kpm - bicg).max()
    none600 = kpm

    # an odd number of moments: rounded up inside (151 products), 301 moments written
    text = kpm_run(cg, "odd", 301, KPMKernel=0, **bounds)
    assert "two moments from each product, 151 products" in text
    head, mu_odd = read_moments(cg)
    assert head["KPMNumMoment"] == 301 and len(mu_odd) == 301
    assert np.abs(mu_odd - mu_exact[:301]).max() < EXACT_TOL
    assert np.abs(mu_odd - mu_none[:301]).max() < 1e-13, np.abs(mu_odd - mu_none[:301]).max()
    _, kpm = read_green(cg)
    ref = kpm_green(mu_odd, z, emin, emax, margin, 0)
    assert np.abs(kpm - ref).max() < FILE_TOL, np.abs(kpm - ref).max()

    # the smallest numbers of moments
    for few in (2, 3):
        text = kpm_run(cg, "few{}".format(few), few, KPMKernel=0, **bounds)
        assert "two moments from each product, {} products".format((few + 1) // 2) in text
        head, mu_few = read_moments(cg)
        assert head["KPMNumMoment"] == few and len(mu_few) == few
        assert np.abs(mu_few - mu_exact[:few]).max() < EXACT_TOL
        assert np.abs(mu_few - mu_none[:few]).max() < 1e-13
        assert np.abs(read_green(cg)[1] - kpm_green(mu_few, z, emin, emax, margin, 0)).max() < FILE_TOL

    # 3. Jackson (the default) and Lorentz kernels, another margin
    kpm_run(cg, "jackson", 200, KPMMargin=0.05, **bounds)
    head, mu = read_moments(cg)
    assert head["KPMMargin"] == 0.05
    _, kpm = read_green(cg)
    assert np.abs(mu - exact.moments(200, emin, emax, 0.05)).max() < EXACT_TOL
    ref = kpm_green(mu, z, emin, emax, 0.05, 1)
    assert np.abs(kpm - ref).max() < FILE_TOL, np.abs(kpm - ref).max()
    # the kernel broadens: it is not the exact function, but it keeps the sum rule
    assert 1e-3 < np.abs(kpm - exact.green(z)).max() < 0.2
    kpm_run(cg, "lorentz", 200, KPMKernel=2, KPMLambda=3.0, **bounds)
    _, kpm = read_green(cg)
    ref = kpm_green(mu_none[:200], z, emin, emax, margin, 2, 3.0)
    assert np.abs(kpm - ref).max() < FILE_TOL, np.abs(kpm - ref).max()

    # off-diagonal: bra operator S^z_1
    text = kpm_run(cg, "bra", 600, namelist="specbra.def", KPMKernel=0, **bounds)
    assert "one moment from each product, 599 products" in text
    head, mu = read_moments(cg)
    assert head["OffDiagonal"] == 1
    assert np.abs(mu - exact.moments(600, emin, emax, margin, True)).max() < EXACT_TOL
    _, kpm = read_green(cg)
    assert np.abs(kpm - exact.green(z, True)).max() < EXACT_TOL
    assert np.abs(kpm - none600).max() > 1e-2  # it is another function

    # 4. CalcSpec = 2: from the saved moments of the diagonal run
    kpm_run(cg, "save", 600, KPMKernel=0, **bounds)
    saved = (cg / MOMENTS).read_text()
    rc.set_key(cg, "calcmod.def", "CalcSpec", 2)
    # The smallest grid still contains its first frequency.
    grid(cg, exact.e0, nomega=1)
    kpm_run(cg, "one_point", 600, KPMKernel=0)
    first, value = read_green(cg)
    np.testing.assert_array_equal(first, omega[:1])
    np.testing.assert_allclose(value, none600[:1], rtol=0, atol=FILE_TOL)
    grid(cg, exact.e0, eta=0.1, nomega=23, lo=-0.5, hi=5.0)
    # no KPMEmin / KPMEmax: taken from the file, and so is KPMMargin (a Note says so)
    text = kpm_run(cg, "recalc", 400, KPMKernel=1, KPMMargin=0.05)
    assert "Calculate the Chebyshev moments" not in text and "Input the Chebyshev moments" in text
    assert "Note: KPMMargin of ModPara" in text and "Note: KPMEmin" not in text
    text = kpm_run(cg, "recalc2", 400, KPMKernel=1, KPMEmin=-10, KPMEmax=10)
    assert "Note: KPMEmin and KPMEmax of ModPara are not used" in text and "Note: KPMMargin" not in text
    assert (cg / MOMENTS).read_text() == saved, "CalcSpec = 2 must not rewrite the moments"
    omega2, kpm = read_green(cg)
    z2 = omega2.real + exact.e0 + 0.1j
    ref = kpm_green(mu_none[:400], z2, emin, emax, margin, 1)
    assert len(z2) == 23 and np.abs(kpm - ref).max() < FILE_TOL, np.abs(kpm - ref).max()
    kpm_run(cg, "toomany", 602, fail="fewer than KPMNumMoment")
    # the whole file is validated, also beyond the moments which are requested
    lines = saved.splitlines()
    assert lines[8].split()[0] == "0" and lines[-1].split()[0] == "599" and len(lines) == 608
    row500 = lines[508].split()
    bad_files = {
        "key": saved.replace("KPMEmin", "KPMemin"),
        "truncated": "\n".join(lines[:458]) + "\n",                # 600 declared, 450 rows
        "nanrow": "\n".join(lines[:508] + ["500 nan " + row500[2]] + lines[509:]) + "\n",
        "infrow": "\n".join(lines[:508] + ["500 " + row500[1] + " inf"] + lines[509:]) + "\n",
        "offdiag": saved.replace("OffDiagonal 0", "OffDiagonal 2"),
        "offdiagnan": saved.replace("OffDiagonal 0", "OffDiagonal nan"),
        "extrarow": saved + "600 0.0 0.0\n",
        "garbage": saved + "end of file\n",
        "column": "\n".join(lines[:508] + [lines[508] + " 1.0"] + lines[509:]) + "\n",
        "order": "\n".join(lines[:508] + [lines[509], lines[508]] + lines[510:]) + "\n",
        "margin": saved.replace("KPMMargin 1.0", "KPMMargin -1.0"),
        "interval": saved.replace(lines[3], "KPMEmin 99.0"),
        "count": saved.replace("KPMNumMoment 600", "KPMNumMoment 600.5"),
        "countrange": saved.replace("KPMNumMoment 600", "KPMNumMoment 4294967898"),
        # a row index which is not representable as an int must not wrap to 0
        "index": saved.replace("\n0 ", "\n4294967296 ", 1),
        "indexneg": saved.replace("\n0 ", "\n-4294967296 ", 1),
        "overflow": "\n".join(lines[:508] + ["500 1e999 0.0"] + lines[509:]) + "\n",
        "attached": "\n".join(lines[:508] + ["500 " + row500[1] + "x " + row500[2]] + lines[509:]) + "\n",
        "crgarbage": saved + "\rgarbage\n",
        "keyattached": saved.replace("KPMEmin ", "KPMEminX ", 1),
        # a NUL byte must not hide what follows it
        "nulrow": saved[:-1] + "\0garbage\n",
        "nulrownoeol": saved[:-1] + "\0garbage",
        "nulline": saved + "\0garbage\n",
        "nulonly": saved + "\0",
        "nulhead": saved.replace("KPMEmax", "KPMEmax\0", 1),
        "longgarbage": saved + "x" * 5000 + "\n",
        "longrow": saved[:-1] + " " * 5000 + "1.0\n",
        # an interval whose scaled half-width overflows
        "scale": saved.replace(lines[3], "KPMEmin -1e308").replace(lines[4], "KPMEmax 1e308")
                      .replace(lines[5], "KPMMargin 1.0"),
    }
    assert bad_files["index"].splitlines()[8].split()[0] == "4294967296"
    for label, content in bad_files.items():
        assert content != saved, label
        if rc.mpi_size() > 1 and label not in ("key", "truncated", "nanrow", "offdiag", "index", "nulline"):
            continue  # (a failing parallel run takes seconds: the reader itself runs on one process)
        (cg / MOMENTS).write_bytes(content.encode())
        kpm_run(cg, "bad_" + label, 400, timeout=120, fail="not a valid file of KPM moments")
    (cg / MOMENTS).write_bytes(b"")
    kpm_run(cg, "bad_empty", 400, timeout=120, fail="zvo_KPMMoments.dat is empty")
    # Not a regular file. A FIFO without a writer would block the open for
    # ever (and the other processes with it): the time limit turns a
    # regression into a failure.
    (cg / MOMENTS).unlink()
    (cg / MOMENTS).mkdir()
    kpm_run(cg, "bad_directory", 400, timeout=60, fail="zvo_KPMMoments.dat is not a regular file")
    (cg / MOMENTS).rmdir()
    os.mkfifo(str(cg / MOMENTS))
    start = time.time()
    kpm_run(cg, "bad_fifo", 400, timeout=60, fail="zvo_KPMMoments.dat is not a regular file")
    print("spectrum_kpm_spin_chain: FIFO at the path of the moments refused in {:.1f} s".format(time.time() - start),
          flush=True)
    (cg / MOMENTS).unlink()
    # accepted: no newline at the end, a very long comment line, a long blank line
    for label, content in (("noeol", saved[:-1]), ("longcomment", saved + "#" + "x" * 5000 + "\n"),
                           ("longblank", saved + " " * 5000 + "\r\n"), ("noeolcr", saved[:-1] + "\r")):
        (cg / MOMENTS).write_bytes(content.encode())
        kpm_run(cg, "ok_" + label, 400, KPMKernel=1)
        assert np.abs(read_green(cg)[1] - ref).max() < FILE_TOL, label
    # harmless: comment and blank lines at the end
    (cg / MOMENTS).write_text(saved + "\n# end\n")
    kpm_run(cg, "trailingcomment", 400, KPMKernel=1)
    jackson400 = read_green(cg)[1]
    assert np.abs(jackson400 - ref).max() < FILE_TOL
    # a file with CRLF line ends (and blank lines made of CR, spaces and tabs) is the same file
    (cg / MOMENTS).write_bytes(saved.replace("\n", "\r\n").encode() + b"\r\n \t\r\n")
    kpm_run(cg, "crlf", 400, KPMKernel=1)
    assert np.array_equal(read_green(cg)[1], jackson400)
    (cg / MOMENTS).write_text(saved)
    # exactly the saved number of moments
    kpm_run(cg, "all", 600, KPMKernel=0)
    ref_all = kpm_green(mu_none, z2, emin, emax, margin, 0)
    assert np.abs(read_green(cg)[1] - ref_all).max() < FILE_TOL
    assert (cg / MOMENTS).read_text() == saved
    (cg / MOMENTS).unlink()
    kpm_run(cg, "nofile", 400, fail="cannot open")
    kpm_run(cg, "recalcbra", 400, namelist="specbra.def", fail="CalcSpec = 2 must not be combined")
    rc.set_key(cg, "calcmod.def", "CalcSpec", 1)
    grid(cg, exact.e0)

    # A vanishing excited state: the spectrum is zero, and the moments which are
    # saved are zero as well (not those left by the run before), so that
    # CalcSpec = 2 gives the zero spectrum again.
    for label, keys in (("zero", bounds), ("zeroauto", {})):
        kpm_run(cg, "before" + label, 200, KPMKernel=0, **bounds)
        assert np.abs(read_moments(cg)[1]).max() > 0.1
        text = kpm_run_zero(cg, label, 100, **keys)
        assert "Norm of an excited vector becomes 0" in text and "the excited state vanishes" in text
        head, mu = read_moments(cg)
        assert head["KPMNumMoment"] == 100 and len(mu) == 100 and np.all(mu == 0.0)
        assert np.all(read_green(cg)[1] == 0.0)
        rc.set_key(cg, "calcmod.def", "CalcSpec", 2)
        for kernel, nmom in ((0, 50), (1, 100), (2, 2), (1, 99)):  # fewer moments and all of them
            kpm_run(cg, "{}recalc{}_{}".format(label, kernel, nmom), nmom, namelist="speczero.def", KPMKernel=kernel)
            assert np.all(read_green(cg)[1] == 0.0) and len(read_green(cg)[1]) == 41
        rc.set_key(cg, "calcmod.def", "CalcSpec", 1)
    # with bra operators the file says so
    kpm_run_zero(cg, "zerobra", 10, namelist="speczerobra.def", **bounds)
    assert read_moments(cg)[0]["OffDiagonal"] == 1

    # 5. automatic bounds (a random vector is used: the interval depends on the
    #    number of the processes, the converged spectrum does not)
    text = kpm_run(cg, "auto", 600, KPMKernel=0)
    assert "Spectral bounds estimated" in text
    head, _ = read_moments(cg)
    assert head["KPMEmin"] < exact.energy[0] and head["KPMEmax"] > exact.energy[-1], head
    width = exact.energy[-1] - exact.energy[0]
    assert head["KPMEmax"] - head["KPMEmin"] < 1.3 * width, head
    _, kpm = read_green(cg)
    assert np.abs(kpm - bicg).max() < FILE_TOL, np.abs(kpm - bicg).max()
    # an eigenvalue outside the interval: stopped, on all the processes
    (cg / MOMENTS).unlink()
    kpm_run(cg, "narrow", 600, KPMKernel=0, timeout=120,
            fail="is outside [KPMEmin, KPMEmax]",
            KPMEmin=exact.energy[0] + 1.0, KPMEmax=exact.energy[-1] + 0.3)
    assert not (cg / MOMENTS).exists(), "spoiled moments must not be saved"

    # 6. rejected input
    kpm_run(cg, "one", 1, fail="KPMNumMoment must be >= 2")
    kpm_run(cg, "minonly", 100, fail="KPMEmin and KPMEmax must be given together", KPMEmin=emin)
    kpm_run(cg, "order", 100, fail="KPMEmin < KPMEmax is required", KPMEmin=emax, KPMEmax=emin)
    kpm_run(cg, "margin", 100, fail="KPMMargin must be a non-negative number", KPMMargin=-0.1, **bounds)
    # finite and ordered, but the scaled half-width overflows: refused at input,
    # also for a vanishing state (which would otherwise save an unusable file)
    for namelist in ("spec.def", "speczero.def"):
        kpm_run(cg, "scale", 100, namelist=namelist, fail="do not give a usable scale",
                KPMEmin="-1e308", KPMEmax="1e308", KPMMargin=1.0)
    assert not (cg / MOMENTS).exists()
    kpm_run(cg, "lambda", 100, fail="KPMLambda must be a positive number", KPMKernel=2, KPMLambda=0, **bounds)
    kpm_run(cg, "kernel", 100, fail="KPMKernel must be 0 (none), 1 (Jackson) or 2 (Lorentz)", KPMKernel=3, **bounds)
    kpm_run(cg, "ss", 100, fail="cannot be used together", SSNumQuad=64, SSRadius=1.0, **bounds)
    for key in ("SSNumQuad", "SSRadius"):
        rc.drop_key(cg, "modpara.def", key)
    kpm_run(cg, "numbra", 100, fail="does not support", SpectrumNumBra=2, **bounds)
    rc.drop_key(cg, "modpara.def", "SpectrumNumBra")
    for value in ("1e100", "64.5", "-0.5", "nan"):
        kpm_run(cg, "integer", value, fail="KPMNumMoment must be a non-negative integer")
    for mode in (3, 4, 5):
        rc.set_key(cg, "calcmod.def", "CalcSpec", mode)
        kpm_run(cg, "mode", 100, fail="supports only CalcSpec = 1", **bounds)
    rc.set_key(cg, "calcmod.def", "CalcSpec", 1)
    # an output file which cannot be opened or written: all the processes fail together
    blocker = cg / MOMENTS
    if blocker.exists():
        blocker.unlink()
    blocker.mkdir()
    kpm_run(cg, "blocked", 100, fail="zvo_KPMMoments.dat", timeout=120, **bounds)
    blocker.rmdir()
    if Path("/dev/full").exists():
        blocker.symlink_to("/dev/full")
        kpm_run(cg, "full", 100, fail="failed to write zvo_KPMMoments.dat", timeout=120, **bounds)
        blocker.unlink()
    rc.set_key(cg, "calcmod.def", "CalcType", 0)
    kpm_run(cg, "lanczos", 100, fail='requires method="CG"', **bounds)
    rc.set_key(cg, "calcmod.def", "CalcType", 3)
    # without the keyword nothing changes: the BiCG result again, and no moments file
    bicg_run(cg, "bicg2")
    assert not (cg / MOMENTS).exists()
    assert np.array_equal(read_green(cg)[1], bicg)

    # 7. other models against the BiCG method
    single = ("SingleExcitation", "=====\nNSingle 1\n=====\n=====\n=====\n0 0 1 1.0 0.0\n")
    pair_x = ("PairExcitation", "=====\nNPairExcitation 2\n=====\n=====\n=====\n"
                                "0 0 0 0 1 0.5 0.0\n0 1 0 1 1 -0.5 0.0\n")
    # S^-_1 with a complex coefficient plus S^z_2: neither Hermitian nor real
    bra_c = ("PairExcitationBra", "=====\nNPairExcitation 3\n=====\n=====\n=====\n"
                                  "1 1 1 0 1 0.6 0.3\n2 0 2 0 1 0.5 -0.2\n2 1 2 1 1 -0.5 0.2\n")
    for name, stan, operators in (
            ("hubbard", "L=6\nmodel=Hubbard\nlattice=chain\nt=1\nU=4\nnelec=6\n2Sz=0\n", single),
            ("spingc", "L=8\nmodel=SpinGC\nlattice=chain\nJ=1\nGamma=0.7\nh=0.3\n", pair_x),
            # Dzyaloshinskii-Moriya (J0xy = -J0yx) and yz terms: imaginary matrix elements
            ("complex", "L=8\nmodel=SpinGC\nlattice=chain\nJ0x=1\nJ0y=1\nJ0z=1\nJ0xy=0.4\nJ0yx=-0.4\n"
                        "J0yz=0.3\nJ0zy=0.3\nGamma=0.5\n", pair_x)):
        if name == "hubbard" and rc.mpi_size() not in (1, 4):
            # an itinerant-electron model needs 4^n processes (and 6 sites are few for 16)
            print("spectrum_kpm_spin_chain: Hubbard part skipped with {} processes".format(rc.mpi_size()),
                  flush=True)
            continue
        err, interval, peak = against_bicg(root, name, stan, operators, 800, FILE_TOL,
                                           bra=bra_c if name == "complex" else None)
        if name == "complex":
            rows = [l.split() for l in (root / name / "interall.def").read_text().splitlines()[5:]]
            assert any(float(r[9]) != 0.0 for r in rows), "this Hamiltonian is not complex"
        print("spectrum_kpm_spin_chain: {}: interval [{:.3f}, {:.3f}], max|G| = {:.2f}, eta = 0.3, "
              "|KPM - BiCG| = {:.1e} (100 moments), {:.1e} (800 moments)"
              .format(name, interval[0], interval[1], peak, err[0], err[1]), flush=True)
    print("spectrum_kpm_spin_chain: all checks passed")


if __name__ == "__main__":
    sys.exit(main())
