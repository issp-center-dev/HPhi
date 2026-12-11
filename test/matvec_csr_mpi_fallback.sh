#!/bin/sh
set -e

# matvec_csr_mpi_fallback: with several MPI processes, the decision "use
# MatvecMode 1 (stored sparse Hamiltonian) or fall back to MatvecMode 0" must
# be taken by all processes together, with exactly one INFO line on stdout.
#   (p) eligible input, no limit: every process stores its block, no fallback
#       line, and the energy equals MatvecMode 0 (tolerance 1e-10);
#   (a) HPHI_MATVEC_CSR_MAX_MB=0.001: every process falls back, one INFO line,
#       energy equals MatvecMode 0;
#   (b) HPHI_MATVEC_CSR_TEST_FAIL_RANK=2 (the build fails on process 2 only):
#       same result as (a);
#   (c) SpinGC: INFO that only the canonical S=1/2 Spin model is supported;
#   (e) a term across processes that the stored matrix does not support (an
#       NBodyInterAll exchange on the process sites 6 and 7): INFO that such
#       terms are not supported yet;
#   (d) time evolution with a time-dependent term: INFO, run in MatvecMode 0.
# Needs MPIRUN with 4 processes (registered as exact:4).

LC_ALL=C; export LC_ALL

testname="matvec_csr_mpi_fallback"
hphi="$(pwd)/../src/HPhi"
tol="0.0000000001"

if [ -z "${MPIRUN}" ]; then
  echo "Error: MPIRUN is not set (needs 4 processes)." >&2
  exit 1
fi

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

# solve DIR MODE: copy DIR to DIR_mMODE, set MatvecMode MODE, run HPhi with MPI.
solve() {
  src="$1"
  mode="$2"
  dst="${src}_m${mode}"
  rm -rf "${dst}"
  cp -r "${src}" "${dst}"
  printf 'MatvecMode %s\n' "${mode}" >> "${dst}/calcmod.def"
  (cd "${dst}" && run_hphi log.txt ${MPIRUN} "${hphi}" -e namelist.def)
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

# expect_count FILE PATTERN N LABEL: PATTERN occurs on exactly N lines.
expect_count() {
  c=$(grep -c "$2" "$1" || true)
  [ "${c}" = "$3" ] || { cat "$1" >&2; fail "$4: expected $3 line(s) matching \"$2\" in $1, found ${c}"; }
}

stored="MatvecMode 1: Hamiltonian stored as a sparse matrix"
reverts="MatvecMode reverts to 0"
limit="MatvecMode 1: the stored matrix would exceed the memory limit"

# make_case DIR: standard-mode input on stdin, then def files with -sdry.
make_case() {
  mkdir -p "$1"
  cat > "$1/stan.in"
  (cd "$1" && run_hphi log_sdry.txt "${hphi}" -sdry stan.in)
}

# ---- Eligible input: Heisenberg chain on sites 0..5 plus two isolated sites
# 6 and 7, which become the process bits for 4 processes and carry no term.
make_case chain <<EOF
model = "Spin"
method = "Lanczos"
lattice = "chain"
L = 6
J = 1.0
2Sz = 0
initial_iv = 1
EOF
(
  cd chain
  awk '$1 == "Nsite" { $2 = 8 } { print }' modpara.def > modpara.tmp
  mv modpara.tmp modpara.def
  awk '$1 == "NlocalSpin" { $2 = 8 } { print }' locspn.def > locspn.tmp
  mv locspn.tmp locspn.def
  printf '6 1\n7 1\n' >> locspn.def
)
grep -q "^Nsite *8" chain/modpara.def || fail "chain: Nsite not patched"
grep -q "^NlocalSpin *8" chain/locspn.def || fail "chain: NlocalSpin not patched"

solve chain 0
reject() { if grep -q "$2" "$1"; then cat "$1" >&2; fail "$3: unexpected \"$2\""; fi; }
reject chain_m0/log.txt "MatvecMode 1" "chain mode 0"

# (p) no limit: stored on every process, no fallback line
solve chain 1
expect_count chain_m1/log.txt "${stored}" 1 "p"
expect_count chain_m1/log.txt "${reverts}" 0 "p"
expect_count chain_m1/log.txt "${limit}" 0 "p"
compare_numbers "p energy" chain_m0/output/zvo_energy.dat chain_m1/output/zvo_energy.dat

# (a) memory limit too small for every process
HPHI_MATVEC_CSR_MAX_MB=0.001; export HPHI_MATVEC_CSR_MAX_MB
rm -rf chain_a
cp -r chain chain_a
solve chain_a 1
unset HPHI_MATVEC_CSR_MAX_MB
expect_count chain_a_m1/log.txt "${limit}" 1 "a"
expect_count chain_a_m1/log.txt "${stored}" 0 "a"
expect_count chain_a_m1/log.txt "MatvecMode 1" 1 "a"
compare_numbers "a energy" chain_m0/output/zvo_energy.dat chain_a_m1/output/zvo_energy.dat

# (b) the build fails on process 2 only: all processes must fall back
HPHI_MATVEC_CSR_TEST_FAIL_RANK=2; export HPHI_MATVEC_CSR_TEST_FAIL_RANK
rm -rf chain_b
cp -r chain chain_b
solve chain_b 1
unset HPHI_MATVEC_CSR_TEST_FAIL_RANK
expect_count chain_b_m1/log.txt "${limit}" 1 "b"
expect_count chain_b_m1/log.txt "${stored}" 0 "b"
expect_count chain_b_m1/log.txt "MatvecMode 1" 1 "b"
compare_numbers "b energy" chain_m0/output/zvo_energy.dat chain_b_m1/output/zvo_energy.dat

# (c) SpinGC: not the canonical S=1/2 Spin model
make_case spingc <<EOF
model = "SpinGC"
method = "Lanczos"
lattice = "chain"
L = 8
J = 1.0
h = 0.3
initial_iv = 1
EOF
solve spingc 0
solve spingc 1
expect_count spingc_m1/log.txt \
  "MatvecMode 1 over MPI supports only the canonical S=1/2 Spin model for now" 1 "c"
expect_count spingc_m1/log.txt "MatvecMode" 1 "c"
expect_count spingc_m1/log.txt "${stored}" 0 "c"
compare_numbers "c energy" spingc_m0/output/zvo_energy.dat spingc_m1/output/zvo_energy.dat

# (e) a Heisenberg chain over all 8 sites (its bonds to the process bits are
# supported) plus an NBodyInterAll exchange on the process sites 6 and 7
# (not supported)
make_case ring <<EOF
model = "Spin"
method = "Lanczos"
lattice = "chain"
L = 8
J = 1.0
2Sz = 0
initial_iv = 1
EOF
printf '    NBodyInterAll  nbodyinterall.def\n' >> ring/namelist.def
cat > ring/nbodyinterall.def <<EOF
========================
NNBodyInterAll 2
========================
========NBodyInterAll===
========================
2 6 1 6 0 7 0 7 1 0.2500000000000000 0.0000000000000000
2 6 0 6 1 7 1 7 0 0.2500000000000000 0.0000000000000000
EOF
solve ring 0
solve ring 1
expect_count ring_m1/log.txt \
  "MatvecMode 1 over MPI does not support terms across processes yet" 1 "e"
expect_count ring_m1/log.txt "MatvecMode" 1 "e"
expect_count ring_m1/log.txt "${stored}" 0 "e"
compare_numbers "e energy" ring_m0/output/zvo_energy.dat ring_m1/output/zvo_energy.dat

# (d) time evolution with a time-dependent term (a pulse)
make_case te_gs <<EOF
model = "Spin"
method = "Lanczos"
lattice = "chain"
L = 8
J = 1.0
2Sz = 0
initial_iv = 1
EigenvecIO = "out"
EOF
(cd te_gs && run_hphi log.txt ${MPIRUN} "${hphi}" -e namelist.def)
mkdir -p te
cp -r te_gs/. te/
(
  cd te
  cat > stan_te.in <<EOF
model = "Spin"
method = "Time-Evolution"
lattice = "Chain"
L = 8
J = 1.0
2Sz = 0
lanczos_max = 20
initial_iv = 1
EigenvecIO = "in"
dt = 0.01
tshift = 0.1
freq = 5.0
PumpType = "Quench"
EOF
  run_hphi log_sdry_te.txt "${hphi}" -sdry stan_te.in
)
solve te 0
solve te 1
expect_count te_m1/log.txt "MatvecMode reverts to 0 (the Hamiltonian depends on time)" 1 "d"
expect_count te_m1/log.txt "${stored}" 0 "d"
compare_numbers "d Flct" te_m0/output/Flct.dat te_m1/output/Flct.dat

echo "MatvecMode 1 fallback is agreed across 4 MPI processes."
