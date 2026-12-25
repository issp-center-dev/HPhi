"""Move selected sites to the highest indices of a fresh spin-1/2 HPhi input."""

import argparse
from pathlib import Path
from shutil import copyfile
from tempfile import TemporaryDirectory


# Zero-based site columns in the data rows of these Expert mode files.
SITE_COLUMNS = {
    "LocSpin": (0,),
    "Trans": (0, 2),
    "CoulombInter": (0, 1),
    "Hund": (0, 1),
    "Exchange": (0, 1),
    "InterAll": (0, 2, 4, 6),
    "OneBodyG": (0, 2),
    "TwoBodyG": (0, 2, 4, 6),
    "PairExcitation": (0, 2),
}


def read_namelist(source):
    entries = {}
    filenames = {"namelist.def", "site-map.dat"}
    for line in (source / "namelist.def").read_text().splitlines():
        fields = line.partition("#")[0].split()
        if not fields:
            continue
        keyword, name = fields
        if keyword not in SITE_COLUMNS and keyword not in ("CalcMod", "ModPara", "SpectrumVec"):
            raise ValueError(f"unsupported namelist entry: {keyword}")
        if Path(name).name != name or name in (".", ".."):
            raise ValueError(f"expected a filename in the input directory: {name}")
        if keyword in entries or name in filenames:
            raise ValueError(f"duplicate or reserved namelist entry: {keyword} {name}")
        entries[keyword] = source / name
        filenames.add(name)
    for required in ("CalcMod", "ModPara", "LocSpin"):
        if required not in entries:
            raise ValueError(f"missing namelist entry: {required}")
    return entries


def parameters(path):
    rows = (line.partition("#")[0].split() for line in path.read_text().splitlines())
    return {row[0].lower(): row[1] for row in rows if len(row) >= 2}


def rewrite_sites(keyword, source, target, old_to_new):
    columns = SITE_COLUMNS[keyword]
    with source.open() as original, target.open("w") as output:
        for _ in range(5):
            line = original.readline()
            if not line:
                raise ValueError(f"{source.name}: incomplete header")
            output.write(line)
        for line_number, line in enumerate(original, start=6):
            fields = line.split()
            if fields:
                if keyword == "LocSpin" and fields[1:] != ["1"]:
                    raise ValueError(f"{source.name}:{line_number}: expected a spin-1/2 site")
                for column in columns:
                    try:
                        fields[column] = str(old_to_new[int(fields[column])])
                    except (IndexError, KeyError, ValueError) as error:
                        raise ValueError(
                            f"{source.name}:{line_number}: invalid site in column {column + 1}"
                        ) from error
            output.write(" ".join(fields) + "\n")


def renumber(source, destination, high_sites):
    if destination.exists():
        raise ValueError(f"output directory already exists: {destination}")
    files = read_namelist(source)
    calc = parameters(files["CalcMod"])
    if calc.get("calcmodel") != "1":
        raise ValueError("this example requires the canonical Spin model (CalcModel 1)")
    imports = ("inputeigenvec", "iev", "inputham", "calcspec", "calcspectrum")
    if calc.get("restart", "0") not in ("0", "1") or any(calc.get(key, "0") != "0" for key in imports):
        raise ValueError("start a fresh calculation with the new site numbering")

    nsite = int(parameters(files["ModPara"])["nsite"])
    selected = set(high_sites)
    if len(selected) != len(high_sites) or any(site < 0 or site >= nsite for site in selected):
        raise ValueError(f"choose distinct sites between 0 and {nsite - 1}")
    new_to_old = [site for site in range(nsite) if site not in selected] + high_sites
    old_to_new = {old: new for new, old in enumerate(new_to_old)}

    # Publish all definitions and their map together after the conversion succeeds.
    with TemporaryDirectory(dir=destination.parent) as temporary:
        staged = Path(temporary) / "input"
        staged.mkdir()
        copyfile(source / "namelist.def", staged / "namelist.def")
        for keyword, path in files.items():
            if keyword in SITE_COLUMNS:
                rewrite_sites(keyword, path, staged / path.name, old_to_new)
            elif keyword in ("CalcMod", "ModPara"):
                copyfile(path, staged / path.name)
            # The SpectrumVec entry names a vector prefix for the fresh run.
        with (staged / "site-map.dat").open("w") as output:
            output.write("# old_site new_site\n")
            for old in range(nsite):
                output.write(f"{old} {old_to_new[old]}\n")
        staged.rename(destination)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="directory produced by HPhi -sdry")
    parser.add_argument("destination", type=Path, help="new directory for the Expert mode input")
    parser.add_argument("--high-sites", type=int, nargs="+", required=True,
                        help="original site numbers, in the desired order at the high end")
    args = parser.parse_args()
    try:
        renumber(args.source, args.destination, args.high_sites)
    except (OSError, ValueError, KeyError) as error:
        parser.exit(1, f"{parser.prog}: {error}\n")
