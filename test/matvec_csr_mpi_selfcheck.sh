#!/bin/sh
set -e

# matvec_csr_mpi_selfcheck: with HPHI_MATVEC_CSR_SELFCHECK=1, MatvecMode 1
# multiplies a random vector by the stored matrix and by the on-the-fly
# Hamiltonian right after the matrix is built, and prints
#   INFO: MatvecMode 1 self-check: max |H v (stored) - H v (on the fly)| = A,
#   |prdct difference| = B
# Both A and B must be below 1e-12, the line must appear exactly once, and
# the final energy must equal MatvecMode 0. Without the variable the line
# must not appear. This step runs one process.

LC_ALL=C; export LC_ALL

testname="matvec_csr_mpi_selfcheck"
hphi="$(pwd)/../src/HPhi"
tol="0.0000000001"

rm -rf "${testname}"
mkdir -p "${testname}"
cd "${testname}"

fail() {
  echo "ERROR: $*" >&2
  exit 1
}

run_hphi() {
  log="$1"
  shift
  "$@" > "${log}" 2>&1 || {
    echo "Command failed: $*" >&2
    tail -50 "${log}" >&2
    exit 1
  }
}

mkdir -p chain
cat > chain/stan.in <<EOT
model = "Spin"
method = "Lanczos"
lattice = "chain"
L = 8
J = 1.0
2Sz = 0
initial_iv = 1
EOT
(cd chain && run_hphi log_sdry.txt "${hphi}" -sdry stan.in)

solve() {
  dst="chain_m$1$2"
  rm -rf "${dst}"
  cp -r chain "${dst}"
  printf 'MatvecMode %s\n' "$1" >> "${dst}/calcmod.def"
  if [ "$2" = "s" ]; then HPHI_MATVEC_CSR_SELFCHECK=1; export HPHI_MATVEC_CSR_SELFCHECK; fi
  (cd "${dst}" && run_hphi log.txt "${hphi}" -e namelist.def)
  unset HPHI_MATVEC_CSR_SELFCHECK
}

solve 0 n
solve 1 n
solve 1 s

if grep -q "self-check" chain_m1n/log.txt; then fail "self-check line without HPHI_MATVEC_CSR_SELFCHECK"; fi

n=$(grep -c "MatvecMode 1 self-check: max |H v (stored) - H v (on the fly)| = " chain_m1s/log.txt || true)
[ "${n}" = "1" ] || { cat chain_m1s/log.txt >&2; fail "expected one self-check INFO line, found ${n}"; }

line=$(grep "MatvecMode 1 self-check" chain_m1s/log.txt)
echo "${line}"
a=$(echo "${line}" | sed -n 's/.*(on the fly)| = \([^,]*\),.*/\1/p')
b=$(echo "${line}" | sed -n 's/.*|prdct difference| = \(.*\)$/\1/p')
[ -n "${a}" ] && [ -n "${b}" ] || fail "cannot parse numbers from: ${line}"
awk -v a="${a}" -v b="${b}" 'BEGIN { exit !(a + 0 < 1e-12 && b + 0 < 1e-12 && a == a && b == b) }' \
  || fail "differences too large: ${a} ${b}"

# the self-check must not change the result
awk -v t="${tol}" '
  function isnum(s) { return s ~ /^[-+]?[0-9]*\.?[0-9]+([eE][-+]?[0-9]+)?$/ }
  FNR == NR { for (i = 1; i <= NF; i++) if (isnum($i)) a[++na] = $i + 0; next }
  { for (i = 1; i <= NF; i++) if (isnum($i)) b[++nb] = $i + 0 }
  END {
    if (na != nb || na == 0) exit 1
    for (i = 1; i <= na; i++) { d = a[i] - b[i]; if (d < 0) d = -d; if (d > t) exit 1 }
  }' chain_m0n/output/zvo_energy.dat chain_m1s/output/zvo_energy.dat \
  || fail "energy changed by the self-check"

echo "MatvecMode 1 self-check agrees with on-the-fly H|v>."
