#!/bin/sh
# Run the installed HPhi after changing the prefix at install time and moving it.
set -eu
build_dir=$(cd "$1" && pwd)
work=$(mktemp -d "${TMPDIR:-/tmp}/hphi-install.XXXXXX")
trap 'rm -rf "$work"' EXIT
cmake --install "$build_dir" --prefix "$work/initial prefix"
mv "$work/initial prefix" "$work/relocated prefix"
mkdir "$work/calculation"
cd "$work/calculation"
unset LD_LIBRARY_PATH DYLD_LIBRARY_PATH DYLD_FALLBACK_LIBRARY_PATH
hphi="$work/relocated prefix/bin/HPhi"
"$hphi" -v
cat > input.in <<'INPUT'
model = "Spin"
method = "CG"
lattice = "chain"
L = 4
J = 1
2Sz = 0
exct = 1
outputmode = "none"
INPUT
"$hphi" -s input.in
if ! awk '$1 == "Energy" {error = $2 + 2; ok = (error >= -1e-9 && error <= 1e-9); count++}
          END {exit !(count == 1 && ok)}' output/zvo_energy.dat; then
  cat output/zvo_energy.dat >&2
  exit 1
fi
