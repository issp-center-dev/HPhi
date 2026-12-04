"""Check mixed-spin additions and removals against an exactly diagonalized site."""
import os
from pathlib import Path
import shlex
import subprocess
import sys
import tempfile

import numpy as np

from spectrum_hubbard_pair_direction import definition, run


def test(folder, command):
    # The two occupied orbitals are the lower spinor on site 0 and spin-up on site 1.
    site = np.array([[-0.2, 0.3+0.4j], [0.3-0.4j, 0.0]])
    hopping = np.diag([0., 0., -1.5, 0.8, 1.4, 1.9, 2.0, 2.2]).astype(complex)
    hopping[:2, :2] = site
    levels, spinors = np.linalg.eigh(site)
    definition(folder / "loc.def", "NlocalSpin", [(i, 0) for i in range(4)], 0)
    definition(folder / "trans.def", "NTransfer",
               [(i//2, i%2, j//2, j%2, -hopping[i,j].real, -hopping[i,j].imag)
                for i,j in zip(*np.nonzero(hopping))])
    params = ("====\nModel_Parameters 0\n====\n====\n====\nCDataFileHead zvo\nCParaFileHead zqp\n====\n"
              "Nsite 4\nNcond 2\nLanczos_max 600\nLanczosEps 17\ninitial_iv -1\nexct 1\n")
    (folder / "mod.def").write_text(params)
    names = "CalcMod calc.def\nModPara mod.def\nLocSpin loc.def\nTrans trans.def\n"
    calc = "CalcModel 0\nCalcType 3\n"
    run(folder, command, calc + "OutputEigenVec 1\n", names)
    (folder / "mod.def").write_text(params + "NOmega 5\nOmegaMin -1.3 .31\nOmegaMax 1.7 .31\n"
                                    "OmegaOrg 0 0\nSpectrumLoopExct 1\nSpectrumNumOp 2\nSpectrumNumBra 2\n")
    names += ("SingleExcitation single_ex_0.def\nSingleExcitationBra single_ex_bra_0.def\n"
              "SpectrumVec zvo_eigenvec\n")
    kets = [[1, 0], [0.2+0.8j, -0.3+0.1j]]
    bras = [[0, 1], [0.7-0.3j, -0.2-0.1j]]
    for create in (0, 1):
        for prefix, label, sets in (("single_ex_", "NSingleExcitation", kets),
                                    ("single_ex_bra_", "NSingleExcitationBra", bras)):
            for i, terms in enumerate(sets):
                definition(folder / f"{prefix}{i}.def", label,
                           [(0, spin, create, c.real, c.imag) for spin, c in enumerate(terms) if c])
        run(folder, command, calc + "CalcSpec 1\n", names)
        # Creation uses the empty upper spinor. Removal uses the occupied lower one.
        overlaps = spinors[:, 1].conj() if create else spinors[:, 0]
        pole = levels[1] if create else -levels[0]
        z = np.linspace(-1.3, 1.7, 5, endpoint=False) + 0.31j
        for k, ket in enumerate(kets):
            for b, bra in enumerate(bras):
                data = np.loadtxt(folder / "output" / f"zvo_DynamicalGreen_0_{k}_{b}.dat")
                np.testing.assert_allclose(data[:, 0] + 1j*data[:, 1], z, rtol=0, atol=1e-10)
                expected = np.dot(bra, overlaps).conj() * np.dot(ket, overlaps) / (z - pole)
                np.testing.assert_allclose(data[:, 2] + 1j*data[:, 3], expected, rtol=0, atol=2e-7)

    # Extra ket and bra sets still have to stay in the same particle-number sector.
    def reject_extra(filename, label, rows, diagnostic):
        path = folder / filename
        saved = path.read_bytes()
        definition(path, label, rows)
        invalid = subprocess.run(command + ["-e", "names.def"], cwd=folder, text=True,
                                 stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        assert invalid.returncode and diagnostic in invalid.stdout, invalid.stdout
        path.write_bytes(saved)

    def reject_ket_and_bra(rows):
        reject_extra("single_ex_1.def", "NSingleExcitation", rows, "operator set 1")
        reject_extra("single_ex_bra_1.def", "NSingleExcitationBra", rows, "bra set 1")

    reject_ket_and_bra([(0, 0, 1, 1, 0), (0, 1, 0, 1, 0)])

    # Explicit Nup/Ndown fixes both spin populations even without a 2Sz keyword.
    spectrum_params = (folder / "mod.def").read_text().replace("Ncond 2", "Nup 1\nNdown 1")
    (folder / "mod.def").write_text(params.replace("Ncond 2", "Nup 1\nNdown 1"))
    definition(folder / "trans.def", "NTransfer",
               [(i//2, i%2, i//2, i%2, -energy.real, 0) for i, energy in enumerate(hopping.diagonal())])
    ground_names = "CalcMod calc.def\nModPara mod.def\nLocSpin loc.def\nTrans trans.def\n"
    run(folder, command, calc + "OutputEigenVec 1\n", ground_names)
    (folder / "mod.def").write_text(spectrum_params)
    (folder / "calc.def").write_text(calc + "CalcSpec 1\n")
    (folder / "names.def").write_text(names)
    for prefix, label in (("single_ex_", "NSingleExcitation"), ("single_ex_bra_", "NSingleExcitationBra")):
        for i in range(2):
            definition(folder / f"{prefix}{i}.def", label, [(0, 0, 1, 1, 0)])
    reject_ket_and_bra([(0, 1, 1, 1, 0)])


if __name__ == "__main__":
    command = shlex.split(os.environ.get("MPIRUN", "")) + [str(Path(sys.argv[1]).resolve())]
    with tempfile.TemporaryDirectory(prefix="mixed-spin-", dir=".") as temp:
        test(Path(temp), command)
