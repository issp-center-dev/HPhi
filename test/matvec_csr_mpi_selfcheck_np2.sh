#!/bin/sh
set -e

# matvec_csr_mpi_selfcheck_np2: MatvecMode 1 (stored sparse Hamiltonian) with
# 2 MPI processes on an input with no term across the processes: a periodic
# S=1/2 Heisenberg chain on sites 0..7 plus an isolated site 8, which becomes
# the process bit and carries no term (2Sz = 1).
#   - with HPHI_MATVEC_CSR_SELFCHECK=1 the self-check line appears once and
#     |H v (stored) - H v (on the fly)| and |prdct difference| are < 1e-12;
#   - the stored-matrix line appears once and nothing falls back;
#   - the energy equals MatvecMode 0 with 2 processes and MatvecMode 0 with
#     1 process (tolerance 1e-10), with and without the self-check.
# Needs MPIRUN with 2 processes (registered as exact:2).

LC_ALL=C; export LC_ALL

testname="matvec_csr_mpi_selfcheck_np2"
hphi="$(pwd)/../src/HPhi"
tol="0.0000000001"

if [ -z "${MPIRUN}" ]; then
  echo "Error: MPIRUN is not set (needs 2 processes)." >&2
  exit 1
fi
MPIRUN1=$(printf '%s\n' "${MPIRUN}" | sed 's/-np [0-9][0-9]*/-np 1/; s/-n [0-9][0-9]*/-n 1/')
[ "${MPIRUN1}" != "${MPIRUN}" ] || { echo "Error: cannot make a 1-process MPIRUN from '${MPIRUN}'." >&2; exit 1; }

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

compare_numbers() {
  label="$1"
  [ -s "$2" ] || fail "${label}: $2 is missing or empty"
  [ -s "$3" ] || fail "${label}: $3 is missing or empty"
  awk -v t="${tol}" -v label="${label}" '
    function isnum(s) { return s ~ /^[-+]?[0-9]*\.?[0-9]+([eE][-+]?[0-9]+)?$/ }
    FNR == NR { for (i = 1; i <= NF; i++) if (isnum($i)) a[++na] = $i + 0; next }
    { for (i = 1; i <= NF; i++) if (isnum($i)) b[++nb] = $i + 0 }
    END {
      if (na != nb || na == 0) { printf "%s: %d vs %d numbers\n", label, na, nb; exit 1 }
      m = 0
      for (i = 1; i <= na; i++) { d = a[i] - b[i]; if (d < 0) d = -d; if (d > m) m = d }
      if (m > t) { printf "%s: max diff %.3e\n", label, m; exit 1 }
    }' "$2" "$3" || exit 1
}

expect_count() {
  c=$(grep -c "$2" "$1" || true)
  [ "${c}" = "$3" ] || { cat "$1" >&2; fail "$4: expected $3 line(s) matching \"$2\" in $1, found ${c}"; }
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
(
  cd chain
  awk '$1 == "Nsite" { $2 = 9 } $1 == "2Sz" { $2 = 1 } { print }' modpara.def > modpara.tmp
  mv modpara.tmp modpara.def
  awk '$1 == "NlocalSpin" { $2 = 9 } { print }' locspn.def > locspn.tmp
  mv locspn.tmp locspn.def
  printf '8 1\n' >> locspn.def
)
grep -q "^Nsite *9" chain/modpara.def || fail "chain: Nsite not patched"
grep -q "^2Sz *1" chain/modpara.def || fail "chain: 2Sz not patched"
grep -q "^NlocalSpin *9" chain/locspn.def || fail "chain: NlocalSpin not patched"

# solve MODE TAG RUNNER: copy chain to chain_<MODE><TAG>, set MatvecMode, run.
solve() {
  dst="chain_m$1$2"
  rm -rf "${dst}"
  cp -r chain "${dst}"
  printf 'MatvecMode %s\n' "$1" >> "${dst}/calcmod.def"
  if [ "$2" = "s" ]; then HPHI_MATVEC_CSR_SELFCHECK=1; export HPHI_MATVEC_CSR_SELFCHECK; fi
  (cd "${dst}" && run_hphi log.txt $3 "${hphi}" -e namelist.def)
  unset HPHI_MATVEC_CSR_SELFCHECK
}

solve 0 p1 "${MPIRUN1}"
solve 0 n "${MPIRUN}"
solve 1 n "${MPIRUN}"
solve 1 s "${MPIRUN}"

stored="MatvecMode 1: Hamiltonian stored as a sparse matrix"
for d in chain_m1n chain_m1s; do
  expect_count "${d}/log.txt" "${stored}" 1 "${d}"
  expect_count "${d}/log.txt" "MatvecMode reverts to 0" 0 "${d}"
  expect_count "${d}/log.txt" "exceed the memory limit" 0 "${d}"
done
expect_count chain_m1n/log.txt "self-check" 0 "no self-check without the variable"
expect_count chain_m1s/log.txt "MatvecMode 1 self-check: max |H v (stored) - H v (on the fly)| = " 1 \
  "self-check"

line=$(grep "MatvecMode 1 self-check" chain_m1s/log.txt)
echo "${line}"
a=$(echo "${line}" | sed -n 's/.*(on the fly)| = \([^,]*\),.*/\1/p')
b=$(echo "${line}" | sed -n 's/.*|prdct difference| = \(.*\)$/\1/p')
[ -n "${a}" ] && [ -n "${b}" ] || fail "cannot parse numbers from: ${line}"
awk -v a="${a}" -v b="${b}" 'BEGIN { exit !(a + 0 < 1e-12 && b + 0 < 1e-12 && a == a && b == b) }' \
  || fail "differences too large: ${a} ${b}"

compare_numbers "mode 0, 2 vs 1 processes" chain_m0p1/output/zvo_energy.dat chain_m0n/output/zvo_energy.dat
compare_numbers "mode 1 vs mode 0, 2 processes" chain_m0n/output/zvo_energy.dat chain_m1n/output/zvo_energy.dat
compare_numbers "mode 1 (self-check) vs mode 0, 2 processes" chain_m0n/output/zvo_energy.dat chain_m1s/output/zvo_energy.dat
compare_numbers "mode 1 (2 processes) vs mode 0 (1 process)" chain_m0p1/output/zvo_energy.dat chain_m1n/output/zvo_energy.dat
for g in zvo_cisajs.dat zvo_cisajscktalt.dat; do
  [ -s "chain_m0n/output/${g}" ] || fail "chain_m0n/output/${g} is missing"
  compare_numbers "${g}: mode 1 vs mode 0, 2 processes" "chain_m0n/output/${g}" "chain_m1n/output/${g}"
  compare_numbers "${g}: mode 1 (2 processes) vs mode 0 (1 process)" "chain_m0p1/output/${g}" "chain_m1n/output/${g}"
done

echo "MatvecMode 1 with 2 MPI processes agrees with on-the-fly H|v>."
