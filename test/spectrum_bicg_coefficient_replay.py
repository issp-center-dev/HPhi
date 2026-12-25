"""Check BiCG coefficient replay against analytic Hubbard dimer and ring spectra."""
from pathlib import Path
import struct
import tempfile

import numpy as np

import restart_common as rc


def prepare(folder, electrons, sites=2):
    rc.generate(folder, f"L={sites}\nmodel=Hubbard\nlattice=chain\nmethod=CG\nt=1\nU=4\n"
                f"nelec={electrons}\n2Sz={electrons}\nexct=1\nEigenVecIO=out\n")
    rc.run(folder, "ground", mpi=False)
    (folder / "single.def").write_text("=====\nNSingle 1\n=====\n=====\n=====\n0 0 0 1 0\n")
    (folder / "spec.def").write_text(
        "ModPara modpara.def\nLocSpin locspn.def\nTrans trans.def\nCoulombIntra coulombintra.def\n"
        "CalcMod calcmod.def\nSpectrumVec zvo_eigenvec_0\nSingleExcitation single.def\n")
    rc.set_key(folder, "modpara.def", "OmegaOrg", "0 0")
    return folder / "output/zvo_TMComponents.dat"


def spectrum(folder, mode, start, label, count=1, width=1.0, fail=None):
    rc.set_key(folder, "calcmod.def", "CalcSpec", mode)
    rc.set_key(folder, "modpara.def", "NOmega", count)
    rc.set_key(folder, "modpara.def", "OmegaMin", f"{start.real:.17g} {start.imag:.17g}")
    rc.set_key(folder, "modpara.def", "OmegaMax", f"{start.real+width:.17g} {start.imag:.17g}")
    result = folder / "output/zvo_DynamicalGreen.dat"
    if result.exists():
        result.unlink()
    rc.run(folder, label, mpi=False, namelist="spec.def", fail=fail)
    if fail is not None:
        assert not result.exists(), "HPhi published a spectrum for a singular system"
        return
    rows = np.loadtxt(result, ndmin=2)
    assert rows.shape == (count, 4)
    return rows[:, 2] + 1j * rows[:, 3]


def check_seed(folder):
    coefficients = prepare(folder, electrons=1)
    rc.set_key(folder, "modpara.def", "PreCG", 1)
    # Both components must survive a double-precision text round trip.
    for z in (0.08j, 1.25e-10j, 3.234567890123456e-11 + 1.234567890123456e-9j):
        direct = spectrum(folder, 1, z, "direct")
        seed = complex(*map(float, coefficients.read_text().splitlines()[1].split()))
        assert seed == z, (seed, z)
        replay = spectrum(folder, 2, z, "same-grid")
        np.testing.assert_allclose([direct[0], replay[0]], 0.5/z, rtol=1e-12, atol=1e-10)


def check_regrid(folder):
    coefficients = prepare(folder, electrons=2)
    direct = spectrum(folder, 1, 1j, "direct")
    np.testing.assert_allclose(direct, [-0.2j], atol=1e-10, rtol=0)
    lines = coefficients.read_text().splitlines(keepends=True)
    assert int(lines[0]) == 2
    # Also exercise the old fixed-decimal seed when it is exactly representable.
    lines[1] = "0.0000000000 1.0000000000\n"
    coefficients.write_text("".join(lines))
    # Each grid contains z=i*eta at the center and regular points on both sides.
    for eta in (1, 1e-9, 0):
        start = -0.5 + 1j*eta
        grid = start + np.arange(3)*0.5
        response = spectrum(folder, 2, start, "regrid", count=3, width=1.5)
        # DynamicalGreen prints ten fractional digits per component.
        np.testing.assert_allclose(response, grid/(grid**2-4), rtol=0, atol=7.1e-11)

    # An exact one-pole projection on a grid whose second frequency is the pole.
    coefficients.write_text("1\n1.0000000000 0.0000000000\n1 0 0 0 1 0\n")
    spectrum(folder, 2, -1.0, "pole", count=2, width=2.0, fail="failed at frequency 2")


def check_ring(folder):
    # Removing an electron from the fully polarized periodic ring gives equal
    # weight to the six hole momenta, including the two degenerate pairs.
    coefficients = prepare(folder, electrons=6, sites=6)
    rc.set_key(folder, "modpara.def", "LanczosEps", 10)
    energies = np.array([-2, -1, -1, 1, 1, 2])
    for mode, start in ((1, -1.4+0.4j), (2, -1.1+0.15j)):
        grid = start + np.arange(7)*0.4
        response = spectrum(folder, mode, start, "ring", count=7, width=2.8)
        expected = np.mean(1/(grid[:, None] - energies), axis=1)
        np.testing.assert_allclose(response, expected, rtol=0, atol=1e-9)
    assert int(coefficients.read_text().splitlines()[0]) >= 4


def check_rejected_vectors(folder):
    # A NaN in the saved shadow residual enters none of the replayed scalars.
    # The solver rejects it at restart, and HPhi must stop there instead of
    # iterating on the rejected state.
    prepare(folder, electrons=6, sites=6)
    rc.set_key(folder, "modpara.def", "LanczosEps", 10)
    start = -1.4 + 0.4j
    spectrum(folder, 3, start, "save-vectors", count=7, width=2.8)
    vectors = folder / "output/zvo_recalcvec_rank_0.dat"
    data = bytearray(vectors.read_bytes())
    # int steps, unsigned long idim_max, then v2, v12, v4, v14 with idim_max+1
    # complex doubles each (element 0 is not used).
    dim = struct.unpack_from("=L", data, 4)[0] if struct.calcsize("L") == 4 else \
        struct.unpack_from("=Q", data, 4)[0]
    header = 4 + struct.calcsize("L")
    assert len(data) == header + 4 * (dim + 1) * 16, (len(data), dim)
    struct.pack_into("=d", data, header + 2 * (dim + 1) * 16 + 16, float("nan"))
    vectors.write_bytes(bytes(data))
    spectrum(folder, 4, start, "nan-in-shadow", count=7, width=2.8,
             fail="BiCG restart data were rejected by the solver")


with tempfile.TemporaryDirectory(prefix="bicg-replay-", dir=Path.cwd()) as temp:
    check_seed(Path(temp) / "one-electron")
    check_regrid(Path(temp) / "two-electron")
    check_ring(Path(temp) / "six-site-ring")
    check_rejected_vectors(Path(temp) / "rejected-vectors")
