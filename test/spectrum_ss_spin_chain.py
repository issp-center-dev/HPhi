"""Sakurai-Sugiura mode of the spectrum calculation (SSNumQuad > 0 in ModPara).

Heisenberg chain, ground state |0>, A = S^z at site 0,
G(z) = <0|A (z - H)^-1 A|0> = sum_n |<n|A|0>|^2 / (z - E_n).

1. 8 sites, a circle around the lowest excitations (method CG): every
   eigenvalue found is an eigenvalue of the full diagonalization, the weights
   are positive, and a larger circle gives the same eigenvalues and weights.
2. 8 sites, method FullDiag as the solver gives the same.
3. 4 sites, a circle around the whole spectrum (few poles): the weights sum
   up to <0|A^2|0> = 1/4, and the poles and residues reproduce the Green's
   function of an ordinary (CalcSpec = Normal) run on the real axis.
4. Too few moments are flagged; invalid or unsupported input is rejected.
"""
from pathlib import Path
import sys

import numpy as np

import restart_common as rc

STAN = "L={}\nmodel=Spin\nlattice=chain\nJ=1\n2Sz=0\n"
PAIR = ("=====\nNPairExcitation 2\n=====\n=====\n=====\n"
        "0 0 0 0 1 0.5 0.0\n0 1 0 1 1 -0.5 0.0\n")
SS_KEYS = ("SSNumQuad", "SSNumMoment", "SSCenter", "SSRadius", "SSTol")


def read_ss(folder):
    path = folder / "output/zvo_SSEigen.dat"
    text = path.read_text().splitlines()
    info = [line for line in text if line.startswith("# NumEigen")][0].split()
    rows = np.loadtxt(path, ndmin=2)
    if rows.size == 0:
        rows = rows.reshape(0, 5)
    assert rows.shape == (int(info[2]), 5), (rows.shape, info)
    path.unlink()
    return rows, int(info[4])


def ss_run(folder, label, center, radius, nq, nmom, fail=None, extra=()):
    for key in SS_KEYS + ("SpectrumNumBra",):
        rc.drop_key(folder, "modpara.def", key)
    rc.set_key(folder, "modpara.def", "SSNumQuad", nq)
    if nmom is not None:
        rc.set_key(folder, "modpara.def", "SSNumMoment", nmom)
    rc.set_key(folder, "modpara.def", "SSCenter", center)
    if radius is not None:
        rc.set_key(folder, "modpara.def", "SSRadius", radius)
    for key, value in extra:
        rc.set_key(folder, "modpara.def", key, value)
    text = rc.run(folder, label, namelist="spec.def", fail=fail, timeout=120)
    if fail is not None:
        assert not (folder / "output/zvo_SSEigen.dat").exists()
        return None
    return read_ss(folder) + (text,)


def prepare(root, name, sites, solver_type=None):
    """Ground state by CG and the input of the spectrum calculation."""
    folder = root / name
    rc.generate(folder, STAN.format(sites) + "method=CG\nEigenVecIO=out\n")
    rc.run(folder, "ground", mpi=(solver_type is None))
    (folder / "pair.def").write_text(PAIR)
    (folder / "spec.def").write_text(
        "ModPara modpara.def\nLocSpin locspn.def\nTrans trans.def\nCoulombInter coulombinter.def\n"
        "Hund hund.def\nExchange exchange.def\nCalcMod calcmod.def\n"
        "PairExcitation pair.def\nSpectrumVec zvo_eigenvec_0\n")
    if solver_type is not None:
        rc.set_key(folder, "calcmod.def", "CalcType", solver_type)
    rc.set_key(folder, "calcmod.def", "CalcSpec", 1)
    rc.set_key(folder, "calcmod.def", "InputEigenVec", 1)
    rc.set_key(folder, "calcmod.def", "OutputEigenVec", 0)
    return folder


def eigenvalues(root, name, sites):
    folder = root / name
    rc.generate(folder, STAN.format(sites) + "method=FullDiag\n")
    rc.run(folder, "fulldiag", mpi=False)
    return np.loadtxt(folder / "output/Eigenvalue.dat", usecols=1)


def main():
    root = rc.fresh_dir("spectrum_ss_spin_chain")

    # 1. 8 sites, the lowest excitations
    exact = eigenvalues(root, "full8", 8)
    e0 = exact.min()
    cg = prepare(root, "cg8", 8)
    rc.set_key(cg, "modpara.def", "OmegaOrg", "{:.16e} 0.0".format(e0))
    rc.set_key(cg, "modpara.def", "OmegaIm", "0.1")  # must be ignored
    rc.set_key(cg, "modpara.def", "NOmega", 0)  # SSNumQuad supplies the grid
    part, rank, text = ss_run(cg, "part", 1.0, 0.9, 64, 16)
    rc.drop_key(cg, "modpara.def", "NOmega")
    assert "OmegaIm (the imaginary part of OmegaOrg) is not used" in text
    assert len(part) == 4 and rank < 16, (part, rank)
    for omega, im, w_re, w_im, energy in part:
        assert abs(omega - 1.0) < 0.9
        assert abs(energy - (omega + e0)) < 1e-12
        assert np.abs(exact - energy).min() < 1e-8, (energy, np.abs(exact - energy).min())
        assert abs(im) < 1e-8 and w_re > 1e-4 and abs(w_im) < 1e-8, (im, w_re, w_im)
    larger, rank, _ = ss_run(cg, "larger", 1.0, 1.3, 64, 16)
    assert rank < 16
    np.testing.assert_allclose(larger[:, [0, 2]], part[:, [0, 2]], rtol=0, atol=1e-8)
    # another circle from the saved BiCG coefficients, without H products
    rc.set_key(cg, "calcmod.def", "CalcSpec", 2)
    replay, rank, text = ss_run(cg, "replay", 1.0, 1.3, 64, 16)
    assert "Iteration     Status" not in text, "CalcSpec 2 must not iterate"
    np.testing.assert_allclose(replay[:, [0, 2]], larger[:, [0, 2]], rtol=0, atol=1e-8)
    rc.set_key(cg, "calcmod.def", "CalcSpec", 1)
    # the default number of moments is SSNumQuad / 4
    default, rank, text = ss_run(cg, "default", 1.0, 0.9, 64, None)
    assert "rank {} of 16".format(rank) in text
    np.testing.assert_allclose(default, part, rtol=0, atol=1e-12)

    # 2. the same with the full diagonalization as the solver
    fd = prepare(root, "fd8", 8, solver_type=2)
    rc.set_key(fd, "modpara.def", "OmegaOrg", "{:.16e} 0.0".format(e0))
    rc.set_key(fd, "modpara.def", "SSNumQuad", 64)
    rc.set_key(fd, "modpara.def", "SSCenter", 1.0)
    rc.set_key(fd, "modpara.def", "SSRadius", 0.9)
    rc.run(fd, "fulldiag", namelist="spec.def", mpi=False)
    by_fd, rank = read_ss(fd)
    assert rank < 16
    np.testing.assert_allclose(by_fd[:, [0, 2]], part[:, [0, 2]], rtol=0, atol=1e-8)

    # 3. 4 sites, the whole spectrum (a chain this short cannot be split over
    #    more than a few processes)
    if rc.mpi_size() > 4:
        print("spectrum_ss_spin_chain: 4-site part skipped with {} processes".format(rc.mpi_size()), flush=True)
    else:
        exact4 = eigenvalues(root, "full4", 4)
        e4 = exact4.min()
        width = exact4.max() - e4
        cg4 = prepare(root, "cg4", 4)
        rc.set_key(cg4, "modpara.def", "OmegaOrg", "{:.16e} 0.0".format(e4))
        whole, rank, _ = ss_run(cg4, "whole", 0.5 * width, 0.5 * width + 1.0, 32, 8)
        assert rank < 8 and len(whole) == rank and rank >= 2, (len(whole), rank)
        assert abs(whole[:, 2].sum() - 0.25) < 1e-10, whole[:, 2].sum()
        for energy in whole[:, 4]:
            assert np.abs(exact4 - energy).min() < 1e-10, energy
        for key in SS_KEYS:
            rc.drop_key(cg4, "modpara.def", key)
        rc.set_key(cg4, "modpara.def", "OmegaIm", "0.1")
        rc.set_key(cg4, "modpara.def", "NOmega", 7)
        rc.set_key(cg4, "modpara.def", "OmegaMin", "-1.0 0.0")
        rc.set_key(cg4, "modpara.def", "OmegaMax", "6.0 0.0")
        rc.run(cg4, "normal", namelist="spec.def")
        assert not (cg4 / "output/zvo_SSEigen.dat").exists()
        rows = np.loadtxt(cg4 / "output/zvo_DynamicalGreen.dat", ndmin=2)
        z = rows[:, 0] + 0.1j
        green = (whole[:, 2][None, :] / (z[:, None] - whole[:, 0][None, :])).sum(axis=1)
        np.testing.assert_allclose(rows[:, 2] + 1j * rows[:, 3], green, rtol=0, atol=1e-9)

    # 4. too few moments: the result is flagged, not silently accepted
    _, rank, text = ss_run(cg, "small", 1.0, 0.9, 8, 2)
    assert rank == 2 and "WARNING: the rank reached SSNumMoment" in text
    # rejected input
    ss_run(cg, "noradius", 1.0, None, 64, 16, fail="SSRadius must be a positive number")
    ss_run(cg, "nq1", 1.0, 0.9, 1, None, fail="SSNumQuad must be >= 2")
    ss_run(cg, "nmom", 1.0, 0.9, 64, 33, fail="SSNumMoment must satisfy")
    ss_run(cg, "tol", 1.0, 0.9, 64, 16, fail="SSTol must satisfy", extra=(("SSTol", 1.0),))
    ss_run(cg, "bra", 1.0, 0.9, 64, 16, fail="does not support", extra=(("SpectrumNumBra", 2),))
    for key, value in (("SSNumQuad", "1e100"), ("SSNumQuad", "64.5"), ("SSNumQuad", "-0.5"),
                       ("SSNumQuad", "nan"), ("SSNumMoment", "-0.5"), ("SSNumMoment", "1e100")):
        rc.set_key(cg, "modpara.def", key, value)
        rc.run(cg, "integer", namelist="spec.def", fail=key + " must be a non-negative integer")
        rc.set_key(cg, "modpara.def", key, 64 if key == "SSNumQuad" else 16)
    # an output file which cannot be opened: all the processes must fail together
    blocker = cg / "output/zvo_DynamicalGreen.dat"
    blocker.unlink()
    blocker.mkdir()
    ss_run(cg, "blocked", 1.0, 0.9, 64, 16, fail="zvo_DynamicalGreen.dat")
    blocker.rmdir()
    blocker = cg / "output/zvo_SSEigen.dat"
    blocker.mkdir()
    for key in SS_KEYS:
        rc.drop_key(cg, "modpara.def", key)
    rc.set_key(cg, "modpara.def", "SSNumQuad", 64)
    rc.set_key(cg, "modpara.def", "SSNumMoment", 16)
    rc.set_key(cg, "modpara.def", "SSCenter", 1.0)
    rc.set_key(cg, "modpara.def", "SSRadius", 0.9)
    rc.run(cg, "blocked2", namelist="spec.def", fail="zvo_SSEigen.dat", timeout=120)
    blocker.rmdir()
    # ... and one which cannot be written (a full device, where there is one)
    if Path("/dev/full").exists():
        blocker.symlink_to("/dev/full")
        rc.run(cg, "full", namelist="spec.def", fail="failed to write zvo_SSEigen.dat", timeout=120)
        blocker.unlink()
    rc.set_key(cg, "calcmod.def", "CalcType", 0)
    ss_run(cg, "lanczos", 1.0, 0.9, 64, 16, fail='requires method="CG" or "FullDiag"')
    print("spectrum_ss_spin_chain: all checks passed")


if __name__ == "__main__":
    sys.exit(main())
