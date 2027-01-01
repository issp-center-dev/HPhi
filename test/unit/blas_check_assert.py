#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Verify a real numerical failure diagnostic, not just a nonzero exit."""
import argparse
import os
import subprocess
import sys

parser = argparse.ArgumentParser()
parser.add_argument("--solver", choices=["ZHEEV", "ZHEEVD"], required=True)
parser.add_argument("--fault", required=True)
parser.add_argument("--rank", type=int, default=0)
parser.add_argument("command", nargs=argparse.REMAINDER)
args = parser.parse_args()
command = args.command
if command and command[0] == "--":
    command = command[1:]
env = os.environ.copy()
env.update(HPHI_TEST_BLAS_FAULT=args.fault, HPHI_TEST_BLAS_SOLVER=args.solver,
           HPHI_TEST_BLAS_RANK=str(args.rank))
try:
    result = subprocess.run(command, env=env, stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT, text=True, timeout=40)
except subprocess.TimeoutExpired:
    sys.exit("MPI/BLAS self-check hung")
print(result.stdout, end="")
check = {"nan": "non-finite eigenvalue", "nan-vector": "non-finite eigenvector",
         "info": "LAPACK status/ABI"}.get(args.fault, args.fault)
info = 1 if args.fault == "info" else 0
expected = f"solver={args.solver} n=3 INFO={info} check={check}"
if not (result.returncode != 0 and expected in result.stdout
        and f"rank={args.rank} " in result.stdout
        and "self-check rejected this run (1 failing rank(s))" in result.stdout
        and "self-check passed" not in result.stdout):
    sys.exit(f"Expected specific failure; return code={result.returncode}, {expected!r}")
