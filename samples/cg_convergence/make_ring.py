"""Write an expert-mode CG input for a 16-site ring of eight spinless fermions."""
import argparse
import cmath
import math
from pathlib import Path


# Physical site labels in traversal order, then the hopping amplitudes for
# distances 1 through 4 in H = -sum(t_d c_x^dagger c_(x+d) + h.c.).
sites = [9, 13, 15, 4, 8, 12, 6, 3, 10, 5, 7, 2, 1, 0, 14, 11]
hoppings = [0.7376361054737702 + 0.4058169273679835j,
            0.2000540094840655 - 0.1299943107301687j,
            0.09228534048237273 - 0.3784587955950026j,
            0.4583634097385381 - 0.1917038280535260j]


def write_definition(path, header, rows):
    with path.open("w") as stream:
        stream.write(f"====\n{header}\n====\n====\n====\n")
        for row in rows:
            print(*row, file=stream)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="new directory for this calculation")
    parser.add_argument("--states", type=int, choices=(3, 4), required=True)
    parser.add_argument("--precision", type=int, choices=(16, 18), required=True)
    args = parser.parse_args()
    directory = args.directory
    directory.mkdir()
    n = len(sites)

    (directory / "names.def").write_text(
        "CalcMod calc.def\nModPara mod.def\nLocSpin loc.def\n"
        "TransSym group.def\nTrans trans.def\nTwoBodyG density.def\n")
    (directory / "calc.def").write_text(
        "CalcModel 7\nCalcType 3\nOutputMode 0\nOutputDataHead 1\nOutputEigenVec 0\n")
    write_definition(directory / "mod.def", "Model_Parameters 0", [
        ("CDataFileHead", "zvo"), ("CParaFileHead", "zqp"), ("====",),
        ("Nsite", n), ("Ncond", 8), ("exct", args.states),
        ("LanczosEps", args.precision), ("Lanczos_max", 3000),
        ("LanczosTarget", 1), ("initial_iv", -1), ("PreCG", 0)])
    write_definition(directory / "loc.def", "NlocalSpin 0", [(site, 0) for site in range(n)])

    transfers = []
    for distance, hopping in enumerate(hoppings, start=1):
        for position, a in enumerate(sites):
            b = sites[(position + distance) % n]
            transfers.extend([(a, 0, b, 0, hopping.real, hopping.imag),
                              (b, 0, a, 0, hopping.real, -hopping.imag)])
    write_definition(directory / "trans.def", f"NTransfer {len(transfers)}", transfers)

    group = []
    for shift in range(n):
        phase = cmath.exp(-2j * math.pi * 4 * shift / n)
        group.append((shift, phase.real, phase.imag))
    for shift in range(n):
        for site in range(n):
            group.append((shift, site, sites[(sites.index(site) + shift) % n], 1))
    write_definition(directory / "group.def", f"NQPTrans {n}", group)
    write_definition(directory / "density.def", "NCisAjsCktAlt 1", [(9, 0, 9, 0, 13, 0, 13, 0)])


if __name__ == "__main__":
    main()
