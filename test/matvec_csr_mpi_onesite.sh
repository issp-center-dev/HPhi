#!/bin/sh
set -e

# matvec_csr_mpi_onesite: MatvecMode 1 (stored sparse Hamiltonian) with MPI
# on inputs whose off-diagonal terms reach the process bits with one site.
# Run through matvec_csr_mpi_onesite_np2.sh (2 processes) and
# matvec_csr_mpi_onesite_np4.sh (4 processes), which set NP.
#
# Model: the 8-site S=1/2 XXZ chain of mpi_spin_partner_basis (Jx = Jy = 1,
# Jz = 0.7, second neighbour J' = 0.4), written
#   - "ex": with Exchange / CoulombInter / Hund as the standard mode writes it;
#   - "ia": with the exchange part as InterAll (complex coefficients, both
#     orders of the two sites, so that the process site is the first and the
#     second factor), plus InterAll terms on the process sites that stay on
#     their process: number operators n_k n_j (k a process site) in both
#     orders and the same-site product c^dag_k c_k' c^dag_k' c_k.
# With 2 processes the process site is 7 and every bond to it has one
# process site. With 4 processes the process sites are 6 and 7; labels 2 and
# 7 are swapped so that the sites 6 and 7 are four bonds apart and not
# bonded to each other. The 4-process run also has
#   - "e0": 2Sz = -6 (one up spin): the process with both process spins up
#     has no state (idim_max = 0); a Hund term on sites 0 and 3 lifts the
#     degeneracy of the one-magnon ground state;
#   - "two": the chain without the swap (bond 6-7, two process sites), which
#     must still fall back with the INFO line.
# For each eligible case:
#   - the stored-matrix line appears once and nothing falls back;
#   - with HPHI_MATVEC_CSR_SELFCHECK=1 |H v (stored) - H v (on the fly)| and
#     |prdct difference| are < 1e-12, also with HPHI_MPI_NOBASISCACHE=1;
#   - energy and one- and two-body Green functions equal MatvecMode 0 with NP
#     processes and with 1 process (tolerance 1e-10), and MatvecMode 1 with
#     1 process equals MatvecMode 0 with 1 process.

LC_ALL=C; export LC_ALL

testname="matvec_csr_mpi_onesite_np${NP}"
hphi="$(pwd)/../src/HPhi"
tol="0.0000000001"

if [ -z "${MPIRUN}" ]; then
  echo "Error: MPIRUN is not set (needs ${NP} processes)." >&2
  exit 1
fi
case "${NP}" in
  2|4) ;;
  *) echo "Error: NP must be 2 or 4, got '${NP}'." >&2; exit 1 ;;
esac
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
      printf "ok   %s: max diff %.3e\n", label, m
    }' "$2" "$3" || exit 1
}

expect_count() {
  cnt=$(grep -c "$2" "$1" || true)
  [ "${cnt}" = "$3" ] || { cat "$1" >&2; fail "$4: expected $3 line(s) matching \"$2\" in $1, found ${cnt}"; }
}

# set_count FILE: rewrite the count on line 2 to the number of lines after
# the 5-line header.
set_count() {
  awk 'NR == FNR { n++; next } FNR == 2 { $2 = n - 5 } { print }' "$1" "$1" > "$1.tmp"
  mv "$1.tmp" "$1"
}

# make_case DIR TWOSZ VARIANT SWAP: standard-mode input, then def edits.
#   VARIANT ex | ia | e0;  SWAP 1 swaps site labels 2 and 7.
make_case() {
  dir="$1"
  mkdir -p "${dir}"
  cat > "${dir}/stan.in" <<EOT
model = "Spin"
method = "Lanczos"
lattice = "chain"
L = 8
Jx = 1.0
Jy = 1.0
Jz = 0.7
J' = 0.4
2Sz = $2
initial_iv = 1
EOT
  (cd "${dir}" && run_hphi log_sdry.txt "${hphi}" -sdry stan.in)
  for f in exchange.def coulombinter.def hund.def greenone.def greentwo.def namelist.def; do
    [ -s "${dir}/${f}" ] || fail "${dir}: ${f} not written"
  done
  case "$3" in
    ia)
      # J S+_i S-_j + h.c. as InterAll; alternate the order of the sites and
      # give the coefficient a phase.
      awk 'NR > 5 && NF == 3 {
             k++; i = $1; j = $2; J = $3
             c = cos(0.3 * k); s = sin(0.3 * k)
             re = J * c; im = J * s
             if (k % 2) {
               printf "%d 0 %d 1 %d 1 %d 0 %.15f %.15f\n", i, i, j, j, re, im
               printf "%d 0 %d 1 %d 1 %d 0 %.15f %.15f\n", j, j, i, i, re, -im
             } else {
               printf "%d 1 %d 0 %d 0 %d 1 %.15f %.15f\n", j, j, i, i, re, im
               printf "%d 1 %d 0 %d 0 %d 1 %.15f %.15f\n", i, i, j, j, re, -im
             }
           }' "${dir}/exchange.def" > "${dir}/ia_body"
      # Terms on the process sites that stay on their process.
      cat >> "${dir}/ia_body" <<EOT
7 0 7 0 2 1 2 1 0.35 0.0
1 1 1 1 7 0 7 0 -0.27 0.0
6 1 6 1 4 0 4 0 0.21 0.0
7 0 7 1 7 1 7 0 0.45 0.0
6 1 6 0 6 0 6 1 0.25 0.0
EOT
      {
        printf '========================\nNInterAll 0\n========================\n'
        printf '========================\n========================\n'
        cat "${dir}/ia_body"
      } > "${dir}/interall.def"
      rm -f "${dir}/ia_body"
      set_count "${dir}/interall.def"
      grep -v '^ *Exchange ' "${dir}/namelist.def" > "${dir}/namelist.tmp"
      mv "${dir}/namelist.tmp" "${dir}/namelist.def"
      if grep -qi "interall" "${dir}/namelist.def"; then fail "${dir}: InterAll already in namelist.def"; fi
      echo "InterAll  interall.def" >> "${dir}/namelist.def"
      rm -f "${dir}/exchange.def"
      ;;
    e0)
      printf '    0     3       0.300000000000000\n' >> "${dir}/hund.def"
      set_count "${dir}/hund.def"
      ;;
  esac
  if [ "$4" = "1" ]; then
    for f in exchange.def coulombinter.def hund.def interall.def greenone.def greentwo.def; do
      [ -f "${dir}/${f}" ] || continue
      case "${f}" in
        exchange.def|coulombinter.def|hund.def) cols="1 2" ;;
        interall.def|greentwo.def) cols="1 3 5 7" ;;
        greenone.def) cols="1 3" ;;
      esac
      awk -v cols="${cols}" '
        BEGIN { nc = split(cols, c, " ") }
        NR > 5 && NF > 0 {
          for (k = 1; k <= nc; k++) {
            x = $(c[k]) + 0
            if (x == 2) $(c[k]) = 7; else if (x == 7) $(c[k]) = 2
          }
        }
        { print }' "${dir}/${f}" > "${dir}/${f}.tmp"
      mv "${dir}/${f}.tmp" "${dir}/${f}"
    done
  fi
}

# solve CASE MODE TAG RUNNER: copy CASE to CASE_mMODETAG, set MatvecMode, run.
solve() {
  dst="$1_m$2$3"
  rm -rf "${dst}"
  cp -r "$1" "${dst}"
  printf 'MatvecMode %s\n' "$2" >> "${dst}/calcmod.def"
  # s: self-check; c: self-check with the partner basis lists not kept
  # (they are then received while the matrix is built)
  case "$3" in
    s) HPHI_MATVEC_CSR_SELFCHECK=1; export HPHI_MATVEC_CSR_SELFCHECK ;;
    c) HPHI_MATVEC_CSR_SELFCHECK=1; HPHI_MPI_NOBASISCACHE=1
       export HPHI_MATVEC_CSR_SELFCHECK HPHI_MPI_NOBASISCACHE ;;
  esac
  (cd "${dst}" && run_hphi log.txt $4 "${hphi}" -e namelist.def)
  unset HPHI_MATVEC_CSR_SELFCHECK HPHI_MPI_NOBASISCACHE
}

# check_selfcheck DIR: one self-check line, both differences < 1e-12.
check_selfcheck() {
  expect_count "$1/log.txt" "MatvecMode 1 self-check: max |H v (stored) - H v (on the fly)| = " 1 \
    "$1 self-check"
  line=$(grep "MatvecMode 1 self-check" "$1/log.txt")
  echo "$1: ${line}"
  a=$(echo "${line}" | sed -n 's/.*(on the fly)| = \([^,]*\),.*/\1/p')
  b=$(echo "${line}" | sed -n 's/.*|prdct difference| = \(.*\)$/\1/p')
  [ -n "${a}" ] && [ -n "${b}" ] || fail "cannot parse numbers from: ${line}"
  awk -v a="${a}" -v b="${b}" 'BEGIN { exit !(a + 0 < 1e-12 && b + 0 < 1e-12 && a == a && b == b) }' \
    || fail "$1: self-check differences too large: ${a} ${b}"
}

stored="MatvecMode 1: Hamiltonian stored as a sparse matrix"
across="MatvecMode 1 over MPI does not support terms across processes yet"

check_eligible() {
  cs="$1"
  solve "${cs}" 0 p1 "${MPIRUN1}"
  solve "${cs}" 1 p1 "${MPIRUN1}"
  solve "${cs}" 0 n "${MPIRUN}"
  solve "${cs}" 1 n "${MPIRUN}"
  solve "${cs}" 1 s "${MPIRUN}"
  solve "${cs}" 1 c "${MPIRUN}"
  for d in "${cs}_m1n" "${cs}_m1s" "${cs}_m1c" "${cs}_m1p1"; do
    expect_count "${d}/log.txt" "${stored}" 1 "${d}"
    expect_count "${d}/log.txt" "MatvecMode reverts to 0" 0 "${d}"
    expect_count "${d}/log.txt" "exceed the memory limit" 0 "${d}"
  done
  expect_count "${cs}_m1n/log.txt" "self-check" 0 "${cs}: no self-check without the variable"
  expect_count "${cs}_m1c/log.txt" "basis lists of partner processes are kept" 0 "${cs}_m1c"
  check_selfcheck "${cs}_m1s"
  check_selfcheck "${cs}_m1c"
  for g in zvo_energy.dat zvo_cisajs.dat zvo_cisajscktalt.dat; do
    compare_numbers "${cs} ${g}: mode 0, ${NP} vs 1 processes" "${cs}_m0p1/output/${g}" "${cs}_m0n/output/${g}"
    compare_numbers "${cs} ${g}: mode 1 vs mode 0, ${NP} processes" "${cs}_m0n/output/${g}" "${cs}_m1n/output/${g}"
    compare_numbers "${cs} ${g}: mode 1 (self-check) vs mode 0, ${NP} processes" "${cs}_m0n/output/${g}" "${cs}_m1s/output/${g}"
    compare_numbers "${cs} ${g}: mode 1 (${NP} processes) vs mode 0 (1 process)" "${cs}_m0p1/output/${g}" "${cs}_m1n/output/${g}"
    compare_numbers "${cs} ${g}: mode 1 vs mode 0, 1 process" "${cs}_m0p1/output/${g}" "${cs}_m1p1/output/${g}"
  done
}

if [ "${NP}" = "2" ]; then
  make_case ex 0 ex 0
  make_case ia 0 ia 0
  check_eligible ex
  check_eligible ia
else
  make_case ex 0 ex 1
  make_case ia 0 ia 1
  make_case e0 -6 e0 1
  make_case two 0 ex 0
  check_eligible ex
  check_eligible ia
  check_eligible e0
  # e0: one up spin in 8 sites. The processes have 6, 1, 1 and 0 states
  # (rank 3 has both process spins up, more than the one up spin); the
  # largest is reported.
  expect_count e0_m1n/log.txt "MAX DIMENSION idim_max=6 *$" 1 "e0 sector"
  solve two 0 n "${MPIRUN}"
  solve two 1 n "${MPIRUN}"
  expect_count two_m1n/log.txt "${across}" 1 "two"
  expect_count two_m1n/log.txt "MatvecMode" 1 "two"
  expect_count two_m1n/log.txt "${stored}" 0 "two"
  compare_numbers "two energy" two_m0n/output/zvo_energy.dat two_m1n/output/zvo_energy.dat
fi

echo "MatvecMode 1 with ${NP} MPI processes agrees with on-the-fly H|v> for one-site inter-process terms."
