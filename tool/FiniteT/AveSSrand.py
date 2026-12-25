#!/usr/bin/env python3
import argparse
from pathlib import Path

import numpy as np


def read_sample(path):
    try:
        data = np.loadtxt(path, ndmin=2)
    except ValueError as exc:
        raise ValueError(f"{path}: {exc}") from exc
    if data.shape[1] != 6 or not len(data):
        raise ValueError(f"{path}: expected six columns of TPQ data")
    steps = data[:, 5]
    if steps[0] not in (0, 1) or not np.all(np.diff(steps) == 1):
        raise ValueError(f"{path}: expected consecutive TPQ step numbers")
    # Split TPQ output normally starts with the infinite-temperature state.
    measured = data[steps != 0]
    if not len(measured):
        raise ValueError(f"{path}: no finite-temperature steps")
    beta, energy, energy_squared = measured[:, :3].T
    if not np.isfinite(measured[:, :3]).all() or np.any(beta == 0):
        raise ValueError(f"{path}: invalid finite-temperature data")
    heat_capacity = beta**2 * (energy_squared - energy**2)
    return steps, np.column_stack((1 / beta, energy, heat_capacity))


def main():
    parser = argparse.ArgumentParser(description="Average split TPQ samples at matching steps.")
    parser.add_argument("-n", dest="samples", type=int, default=5, help="Number of samples.")
    parser.add_argument("-o", dest="output", default="ave_TPQ.dat", help="Output filename.")
    args = parser.parse_args()
    if args.samples < 1:
        parser.error("the number of samples must be positive")

    samples = []
    try:
        for n in range(args.samples):
            path = Path("output") / f"SS_rand{n}.dat"
            steps, values = read_sample(path)
            if n == 0:
                reference = steps
            elif not np.array_equal(steps, reference):
                raise ValueError(f"{path}: TPQ steps differ from output/SS_rand0.dat")
            samples.append(values)
        means = np.mean(samples, axis=0)
        deviations = np.std(samples, axis=0)
        with open(args.output, "w") as out:
            for mean, deviation in zip(means, deviations):
                print(mean[0], deviation[0], mean[1], deviation[1], mean[2], deviation[2], file=out)
    except (OSError, ValueError) as exc:
        parser.exit(1, f"{parser.prog}: {exc}\n")


if __name__ == "__main__":
    main()
