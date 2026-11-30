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
#   - "two": the chain without the swap (bond 6-7, terms with both sites on
#     the process bits), and "ia2", its InterAll form; both use the stored
#     matrix and are checked like the other cases;
#   - "st": a star, the sites 0..5 bonded only to the process sites 6 and 7
#     (different couplings for every bond) plus the bond 6-7, 2Sz = -4: the
#     processes have 15, 6, 6 and 1 states and the partner blocks are larger
#     than the in-process blocks. It is checked like the other cases, and a
#     build that fails on one process only, inside the pairwise build of the
#     partner blocks, is tested on it (see check_stage_failure below). On
#     "e0" the in-process enumeration of the largest process needs more
#     memory than its partner blocks, so no limit fails there inside a stage
#     only.
# The partner-block line reports 1 partner with 2 processes, 2 with 4
# processes and the swap, 3 without it.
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
#   VARIANT ex | ia | e0 | star;  SWAP 1 swaps site labels 2 and 7.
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
    star)
      # Sites 0..5 are bonded only to the process sites 6 and 7 (different
      # couplings for every bond), plus the bond 6-7.
      for f in exchange.def coulombinter.def hund.def; do
        head -5 "${dir}/${f}" > "${dir}/${f}.tmp"
        case "${f}" in
          exchange.def)
            awk 'BEGIN { for (a = 0; a < 6; a++) {
                   printf "%d 6 %.15f\n", a, 0.50 + 0.07 * a
                   printf "%d 7 %.15f\n", a, 0.45 - 0.04 * a }
                 printf "6 7 0.6\n" }' >> "${dir}/${f}.tmp" ;;
          coulombinter.def)
            awk 'BEGIN { for (a = 0; a < 6; a++) {
                   printf "%d 6 %.15f\n", a, 0.30 + 0.05 * a
                   printf "%d 7 %.15f\n", a, 0.25 - 0.03 * a }
                 printf "6 7 0.4\n" }' >> "${dir}/${f}.tmp" ;;
          hund.def)
            printf '0 6 0.10\n3 7 0.15\n' >> "${dir}/${f}.tmp" ;;
        esac
        mv "${dir}/${f}.tmp" "${dir}/${f}"
        set_count "${dir}/${f}"
      done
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
limit="MatvecMode 1: the stored matrix would exceed the memory limit"

# check_partners DIR N: the partner-block line appears once and reports N.
check_partners() {
  expect_count "$1/log.txt" "MatvecMode 1 over MPI: .* partner blocks per rank (max)" 1 "$1 partner line"
  np=$(sed -n 's/.*MatvecMode 1 over MPI: \([0-9]*\) partner blocks per rank (max).*/\1/p' "$1/log.txt")
  [ "${np}" = "$2" ] || fail "$1: expected $2 partner blocks per rank, got '${np}'"
}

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

# check_stage_failure CASE: a memory limit that every process's in-process
# block fits but that one process exceeds while it builds a partner block.
# A run with HPHI_MATVEC_CSR_DEBUG=1 and no limit gives each process's bytes
# after the in-process block ("self used"), at the largest point of each
# pairwise stage ("stage need") and with the buffers ("buffers need"). The
# process r0 with the largest requirement must be unique; the limit is put
# halfway between max(requirement of every other process, in-process block
# of r0) and r0's largest stage need. Then r0, and only r0, reports
# status=limit in a stage, its partners report status=partner, nobody fails
# in the in-process block, all processes fall back with one INFO line, the
# run finishes (timeout) and the energy equals MatvecMode 0.
check_stage_failure() {
  cs="$1"
  d0="${cs}_m1dbg"
  rm -rf "${d0}"
  cp -r "${cs}" "${d0}"
  printf 'MatvecMode 1\n' >> "${d0}/calcmod.def"
  (cd "${d0}" && HPHI_MATVEC_CSR_DEBUG=1 && export HPHI_MATVEC_CSR_DEBUG && run_hphi log.txt timeout 600 ${MPIRUN} "${hphi}" -e namelist.def)
  expect_count "${d0}/log.txt" "${stored}" 1 "${d0}"
  expect_count "${d0}/log.txt" "^CSRDBG rank=[0-9]* self used=" "${NP}" "${d0} debug lines"
  plan=$(awk -v np="${NP}" '
    /^CSRDBG/ {
      r = $2; sub(/rank=/, "", r); r += 0
      for (i = 3; i <= NF; i++) {
        split($i, kv, "=")
        if (kv[1] == "used" && $3 == "self") { self[r] = kv[2] + 0; v = kv[2] + 0 }
        else if (kv[1] == "need") { v = kv[2] + 0; if ($3 ~ /^stage=/ && v > sn[r]) sn[r] = v }
        else continue
        if (v > req[r]) req[r] = v
      }
    }
    END {
      r0 = 0
      for (r = 1; r < np; r++) if (req[r] > req[r0]) r0 = r
      m = 0
      for (r = 0; r < np; r++) if (r != r0 && req[r] > m) m = req[r]
      if (!(req[r0] > m)) { printf "ERR requirement of process %d is not unique\n", r0; exit }
      lo = (m > self[r0]) ? m : self[r0]
      hi = sn[r0]
      if (!(hi > lo + 8)) { printf "ERR no window: lo %d hi %d\n", lo, hi; exit }
      printf "%d %d %d %d\n", r0, lo, hi, int((lo + hi) / 2)
    }' "${d0}/log.txt")
  echo "${cs} stage failure plan (r0 lo hi cap bytes): ${plan}"
  case "${plan}" in ERR*|"") cat "${d0}/log.txt" >&2; fail "${cs}: ${plan}" ;; esac
  set -- ${plan}
  r0=$1; capb=$4
  mb=$(awk -v b="${capb}" 'BEGIN { printf "%.12f", (b + 0.5) / 1048576.0 }')
  d1="${cs}_m1cap"
  rm -rf "${d1}"
  cp -r "${cs}" "${d1}"
  printf 'MatvecMode 1\n' >> "${d1}/calcmod.def"
  (cd "${d1}" && HPHI_MATVEC_CSR_DEBUG=1 && HPHI_MATVEC_CSR_MAX_MB="${mb}" &&
     export HPHI_MATVEC_CSR_DEBUG HPHI_MATVEC_CSR_MAX_MB && run_hphi log.txt timeout 600 ${MPIRUN} "${hphi}" -e namelist.def)
  expect_count "${d1}/log.txt" "^CSRDBG .*status=limit" 1 "${d1}: one process over the limit"
  expect_count "${d1}/log.txt" "^CSRDBG rank=${r0} stage=[0-9]* .*status=limit" 1 "${d1}: process ${r0} in a stage"
  n=$(grep -c "^CSRDBG .*status=partner" "${d1}/log.txt" || true)
  [ "${n}" -ge 1 ] || { cat "${d1}/log.txt" >&2; fail "${d1}: no partner saw the failure"; }
  expect_count "${d1}/log.txt" "^CSRDBG .* self used=.* ok=0" 0 "${d1}: in-process blocks fit"
  expect_count "${d1}/log.txt" "${limit}" 1 "${d1}"
  expect_count "${d1}/log.txt" "${stored}" 0 "${d1}"
  expect_count "${d1}/log.txt" "MatvecMode 1" 1 "${d1}"
  grep "^CSRDBG rank=${r0} " "${d1}/log.txt"
  compare_numbers "${cs} energy after a failure in a stage" "${cs}_m0n/output/zvo_energy.dat" "${d1}/output/zvo_energy.dat"
}

if [ "${NP}" = "2" ]; then
  make_case ex 0 ex 0
  make_case ia 0 ia 0
  check_eligible ex
  check_eligible ia
  check_partners ex_m1n 1
  check_partners ia_m1n 1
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
  make_case ia2 0 ia 0
  check_eligible two
  check_eligible ia2
  check_partners ex_m1n 2
  check_partners ia_m1n 2
  check_partners e0_m1n 2
  check_partners two_m1n 3
  check_partners ia2_m1n 3
  make_case st -4 star 0
  check_eligible st
  check_partners st_m1n 3
  check_stage_failure st
fi

echo "MatvecMode 1 with ${NP} MPI processes agrees with on-the-fly H|v> for inter-process terms."
