"""Run each tutorial in the current directory and verify the outputs it declares."""
import argparse
from pathlib import Path
import subprocess
import sys
import time


def file_stamp(path):
    try:
        stat = path.stat()
    except FileNotFoundError:
        return None
    return stat.st_ino, stat.st_mtime_ns, stat.st_ctime_ns, stat.st_size


def run_tutorial(folder, executable):
    manifest = folder / "check_file.txt"
    outputs = [folder / "output" / name.strip()
               for name in manifest.read_text().splitlines() if name.strip()]
    if not outputs:
        raise ValueError(f"{manifest} lists no expected outputs")
    before = {path: file_stamp(path) for path in outputs}
    log_path = folder / "std.out"
    with log_path.open("w") as log:
        result = subprocess.run(["sh", "-e", "run.sh", str(executable)], cwd=folder,
                                stdout=log, stderr=subprocess.STDOUT)
    if result.returncode:
        raise ValueError(f"run.sh exited with status {result.returncode} (see {log_path})")
    for path in outputs:
        if not path.is_file() or path.stat().st_size == 0:
            raise ValueError(f"missing or empty output: {path}")
        if file_stamp(path) == before[path]:
            raise ValueError(f"this run did not update {path}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("HPhi", type=Path, help="relative or absolute path to the HPhi executable")
    executable = parser.parse_args().HPhi.resolve()
    folders = sorted(p for p in Path.cwd().glob("tutorial*") if p.is_dir())
    if not folders:
        parser.exit(1, "No tutorial directories found. Run from the samples directory.\n")
    failed = False
    for folder in folders:
        print(f"Running {folder.name}", flush=True)
        start = time.monotonic()
        try:
            run_tutorial(folder, executable)
        except (OSError, ValueError) as error:
            print(f"FAILED {folder.name}: {error}", file=sys.stderr, flush=True)
            failed = True
        else:
            print(f"OK {folder.name} ({time.monotonic() - start:.2f} s)", flush=True)
    return int(failed)


if __name__ == "__main__":
    sys.exit(main())
