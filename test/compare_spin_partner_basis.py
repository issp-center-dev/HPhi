"""Compare the cached and uncached outputs of mpi_spin_partner_basis.sh."""

import math
import sys
from itertools import zip_longest
from pathlib import Path


TOLERANCE = 1e-10
ENERGY_LABELS = ("Energy", "Doublon", "Sz")


def compare(left, right, columns, labels=()):
    data_rows = 0
    max_difference = 0.0
    for row, (left_line, right_line) in enumerate(zip_longest(left, right), 1):
        if left_line is None or right_line is None:
            raise ValueError(f"line {row}: files have different numbers of lines")
        left_fields, right_fields = left_line.split(), right_line.split()
        if not left_fields or left_fields[0] == "#":
            if left_fields != right_fields:
                raise ValueError(f"line {row}: blank line or header differs")
            continue
        if len(left_fields) != columns or len(right_fields) != columns:
            raise ValueError(f"line {row}: expected {columns} fields, "
                             f"got {len(left_fields)} and {len(right_fields)}")
        if labels:
            if data_rows == len(labels):
                raise ValueError(f"line {row}: unexpected extra labeled row")
            expected = labels[data_rows]
            if left_fields[0] != expected or right_fields[0] != expected:
                raise ValueError(f"line {row}: expected {expected!r}, "
                                 f"got {left_fields[0]!r} and {right_fields[0]!r}")

        for col in range(1 if labels else 0, columns):
            location = f"line {row}, column {col + 1}"
            try:
                first, second = float(left_fields[col]), float(right_fields[col])
            except ValueError:
                raise ValueError(f"{location}: expected numbers, got "
                                 f"{left_fields[col]!r} and {right_fields[col]!r}") from None
            if not (math.isfinite(first) and math.isfinite(second)):
                raise ValueError(f"{location}: non-finite value ({first}, {second})")
            difference = abs(first - second)
            if difference >= TOLERANCE:
                raise ValueError(f"{location}: |{first} - {second}| = {difference} >= {TOLERANCE}")
            max_difference = max(max_difference, difference)
        data_rows += 1
    if not data_rows:
        raise ValueError("no numeric data rows")
    if labels and data_rows != len(labels):
        raise ValueError(f"expected {len(labels)} labeled rows, got {data_rows}")
    return max_difference


def main(cache, nocache):
    outputs = (
        ("CG energy", "cg_energy.dat", 2, ("State",) + ENERGY_LABELS),
        ("CG two-body Green", "cg_green2.dat", 10, ()),
        ("S+S- spectrum", "spec_green.dat", 4, ()),
        ("Lanczos, no batching", "lz_energy.dat", 2, ENERGY_LABELS),
        ("TPQ", "tpq_ss.dat", 6, ()),
    )
    failed = False
    for title, name, columns, labels in outputs:
        try:
            with (cache / name).open() as left, (nocache / name).open() as right:
                difference = compare(left, right, columns, labels)
        except (OSError, ValueError) as error:
            print(f"FAIL {title} ({name}): {error}", file=sys.stderr)
            failed = True
        else:
            print(f"ok   {title}: max difference {difference}")
    return int(failed)


if __name__ == "__main__":
    sys.exit(main(Path(sys.argv[1]), Path(sys.argv[2])))
