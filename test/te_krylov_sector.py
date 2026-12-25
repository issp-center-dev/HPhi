"""Krylov time evolution in a symmetry sector (TransSym).

The two tests of the time evolution in a symmetry sector (static quench,
and time-dependent TEOneBody / TETwoBody / Laser) compare every vector and
observable with a dense propagation of numpy. They are run here once more
with TEKrylovDim > 0 added to ModPara, in a directory of their own; every
time evolution must then have used the Krylov subspace method, and the
record of the sector must name it.
"""
import os
from pathlib import Path
import runpy
import sys

import restart_common as rc

KRYLOV = "Start: TimeEvolution by Krylov Subspace Method"
TAYLOR = "Start: TimeEvolution by Taylor Expansion"


def main():
    here = Path(__file__).resolve().parent
    sys.argv[1] = rc.hphi()  # absolute: the working directory changes
    root = rc.fresh_dir("te_krylov_sector").resolve()
    os.environ["HPHI_TEST_TE_MODPARA"] = "TEKrylovDim 12\nTEKrylovTol 1e-13\n"
    os.chdir(str(root))
    for name in ("symmetry_te", "symmetry_te_dynamic"):
        runpy.run_path(str(here / (name + ".py")), run_name="__main__")
        logs = [p.read_text(errors="replace") for p in (root / name).rglob("*.log")]
        krylov = sum(KRYLOV in text for text in logs)
        taylor = sum(TAYLOR in text for text in logs)
        assert krylov > 0 and taylor == 0, (name, krylov, taylor)
        # the record of the sector of a time evolution names the method
        # (te_integrator is written for a time-dependent Hamiltonian only)
        records = [p.read_text() for p in (root / name).rglob("zvo_symmetry_sector.dat")]
        evolved = [text for text in records if "expand_coef=" in text]
        assert evolved and all("te_krylov_dim=12" in text for text in evolved), name
        assert not any("right_endpoint_taylor" in text for text in records)
        if name == "symmetry_te_dynamic":
            assert any("te_integrator=right_endpoint_krylov" in text for text in evolved)
        print("{}: {} time evolutions by the Krylov subspace method, none by the Taylor expansion"
              .format(name, krylov), flush=True)
    print("te_krylov_sector PASS", flush=True)


if __name__ == "__main__":
    main()
