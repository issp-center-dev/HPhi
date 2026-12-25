#!/bin/sh
set -e

# matvec_csr_mpi_equiv: MatvecMode 1 (stored sparse Hamiltonian) gives the
# same results as MatvecMode 0 (on-the-fly multiplication) with 1, 2 and 4
# MPI processes, for every calculation type that can use it: Lanczos, CG,
# TPQ, cTPQ and time evolution with a time-independent Hamiltonian
# (registered as exact:4; the 1- and 2-process commands are made from
# MPIRUN).
#
# Model: the 8-site S=1/2 XXZ chain of mpi_spin_partner_basis (Jx = Jy = 1,
# Jz = 0.7, second neighbour J' = 0.4, periodic). With 2 processes site 7
# is on the process bits (terms with one such site); with 4 processes sites
# 6 and 7 are, and the bond 6-7 gives terms with both sites there in
# addition to the one-site terms (3 partner blocks per process).
#   - "pl": 2Sz = 0;
#   - "e0": 2Sz = -6 (one up spin) and a Hund term on sites 0 and 3 that
#     lifts the degeneracy of the one-magnon ground state. With 4 processes
#     the process with both process spins up has no state (idim_max = 0)
#     while the bond 6-7 still connects the other processes pairwise.
#
# For every case, process count and calculation type, the run with
# MatvecMode 1 must print the stored-matrix line once and must not fall
# back, and must agree within 1e-10 with MatvecMode 0 at the same process
# count:
#   - Lanczos, CG: energy and the one- and two-body Green functions;
#   - TPQ, cTPQ (same random vector, initial_iv): SS_rand*.dat,
#     Norm_rand*.dat, Flct_rand*.dat and the Green functions of every
#     measured step;
#   - time evolution: the initial state is the Lanczos ground state (written
#     by the MatvecMode 0 Lanczos run at the same process count), evolved
#     with the Hamiltonian plus a static Hund term (the pump table keeps its
#     time steps but has no terms, so the Hamiltonian does not depend on
#     time); SS.dat, Norm.dat, Flct.dat and the Green functions of every
#     measured step.
# The results that do not depend on a random vector (Lanczos, CG, time
# evolution) must also agree with MatvecMode 0 on 1 process.
#
# FullDiag: with 1 process MatvecMode 1 is used and must agree with
# MatvecMode 0 (eigenvalues, zvo_phys, Green functions of every
# eigenstate). With more than one process FullDiag needs a distributed
# solver (ScaLAPACK), and MatvecMode 1 is not used there: on a build with
# ScaLAPACK (HPHI_HAS_SCALAPACK=1) the 4-process run must print the
# fallback line once, agree with MatvecMode 0 with 4 processes and have the
# eigenvalues of the 1-process run; without ScaLAPACK that part is skipped.

LC_ALL=C; export LC_ALL

testname="matvec_csr_mpi_equiv"
hphi="$(pwd)/../src/HPhi"
tol="0.0000000001"

if [ -z "${MPIRUN}" ]; then
  echo "Error: MPIRUN is not set (needs 4 processes)." >&2
  exit 1
fi
mpirun_np() {
  r=$(printf '%s\n' "${MPIRUN}" | sed "s/-np [0-9][0-9]*/-np $1/; s/-n [0-9][0-9]*/-n $1/")
  [ "${r}" != "${MPIRUN}" ] || [ "$1" = 4 ] ||
    { echo "Error: cannot make a $1-process MPIRUN from '${MPIRUN}'." >&2; exit 1; }
  printf '%s\n' "${r}"
}
MPIRUN1=$(mpirun_np 1)
MPIRUN2=$(mpirun_np 2)
MPIRUN4=$(mpirun_np 4)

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

# compare_files LABEL DIR_A DIR_B GLOB...: every file of DIR_A/output that
# matches a GLOB (each GLOB must match at least one) is compared with the
# file of the same name in DIR_B/output. (Its variables are prefixed cf_:
# compare_numbers sets "label".)
compare_files() {
  cf_label="$1"
  cf_a="$2"
  cf_b="$3"
  shift 3
  set +f
  for cf_g in "$@"; do
    cf_found=0
    for cf_f in "${cf_a}"/output/${cf_g}; do
      [ -e "${cf_f}" ] || continue
      cf_found=1
      cf_n=$(basename "${cf_f}")
      compare_numbers "${cf_label} ${cf_n}" "${cf_f}" "${cf_b}/output/${cf_n}"
    done
    [ "${cf_found}" = 1 ] || { ls "${cf_a}/output" >&2; fail "${cf_label}: no file ${cf_g} in ${cf_a}/output"; }
  done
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

# add_hund DIR I J VALUE: one more Hund term (diagonal).
add_hund() {
  [ -s "$1/hund.def" ] || fail "$1: hund.def not written"
  printf '%d %d %s\n' "$2" "$3" "$4" >> "$1/hund.def"
  set_count "$1/hund.def"
}

stored="MatvecMode 1: Hamiltonian stored as a sparse matrix"
overmpi="MatvecMode 1 over MPI:"

# make_case DIR CASE METHOD: standard-mode input for the method, then the
# edits of the case.
make_case() {
  dir="$1"
  case "$2" in
    pl) twosz=0 ;;
    e0) twosz=-6 ;;
    *) fail "unknown case $2" ;;
  esac
  case "$3" in
    Lanczos) extra='method = "Lanczos"
EigenvecIO = "out"' ;;
    CG) extra='method = "CG"' ;;
    TPQ) extra='method = "TPQ"
NumAve = 2
Lanczos_max = 30
ExpecInterval = 10' ;;
    cTPQ) extra='method = "cTPQ"
NumAve = 2
Lanczos_max = 30
ExpecInterval = 10' ;;
    TE) extra='method = "Time-Evolution"
EigenvecIO = "in"
Lanczos_max = 20
ExpecInterval = 5
dt = 0.05
PumpType = "Quench"' ;;
    FullDiag) extra='method = "FullDiag"' ;;
    *) fail "unknown method $3" ;;
  esac
  mkdir -p "${dir}"
  cat > "${dir}/stan.in" <<EOT
model = "Spin"
lattice = "chain"
L = 8
Jx = 1.0
Jy = 1.0
Jz = 0.7
J' = 0.4
2Sz = ${twosz}
initial_iv = 1
${extra}
EOT
  (cd "${dir}" && run_hphi log_sdry.txt "${hphi}" -sdry stan.in)
  for f in greenone.def greentwo.def namelist.def calcmod.def; do
    [ -s "${dir}/${f}" ] || fail "${dir}: ${f} not written"
  done
  [ "$2" = e0 ] && add_hund "${dir}" 0 3 0.3
  if [ "$3" = TE ]; then
    # A quench by a static term: keep the time steps of the pump table but
    # none of its terms (the Hamiltonian does not depend on time), and add
    # a Hund term on sites 1 and 5 to the Hamiltonian of the ground state.
    [ -s "${dir}/tetwo.def" ] || fail "${dir}: tetwo.def not written"
    awk 'NR <= 5 { print; next }
         skip > 0 { skip--; next }
         NF == 2 { print $1, 0; skip = $2; n++ }
         END { if (n == 0) exit 1 }' "${dir}/tetwo.def" > "${dir}/tetwo.tmp" ||
      fail "${dir}: no time steps in tetwo.def"
    mv "${dir}/tetwo.tmp" "${dir}/tetwo.def"
    add_hund "${dir}" 1 5 0.5
  fi
  return 0
}

# solve DIR MODE MPIRUN_CMD [INPUT_DIR]: copy DIR to DIR_mMODE, set
# MatvecMode MODE, copy the eigenvectors of INPUT_DIR (if given) and run.
solve() {
  src="$1"
  mode="$2"
  run="$3"
  dst="${src}_m${mode}"
  rm -rf "${dst}"
  cp -r "${src}" "${dst}"
  printf 'MatvecMode %s\n' "${mode}" >> "${dst}/calcmod.def"
  if [ -n "$4" ]; then
    mkdir -p "${dst}/output"
    cp "$4"/output/zvo_eigenvec_* "${dst}/output/" || fail "${dst}: no eigenvectors in $4"
  fi
  (cd "${dst}" && run_hphi log.txt ${run} "${hphi}" -e namelist.def)
}

# check_logs DIR NP CASE: the mode 0 run does not mention MatvecMode 1; the
# mode 1 run stores the matrix once and does not fall back.
check_logs() {
  expect_count "$1_m0/log.txt" "MatvecMode 1" 0 "$1 mode 0"
  expect_count "$1_m1/log.txt" "${stored}" 1 "$1 mode 1"
  expect_count "$1_m1/log.txt" "MatvecMode reverts" 0 "$1 mode 1"
  expect_count "$1_m1/log.txt" "would exceed the memory limit" 0 "$1 mode 1"
  case "$2" in
    1) expect_count "$1_m1/log.txt" "${overmpi}" 0 "$1 mode 1" ;;
    2) expect_count "$1_m1/log.txt" "${overmpi} 1 partner blocks per rank" 1 "$1 mode 1" ;;
    4) expect_count "$1_m1/log.txt" "${overmpi} 3 partner blocks per rank" 1 "$1 mode 1" ;;
  esac
  if [ "$2" = 4 ] && [ "$3" = e0 ]; then
    # Process dimensions 6, 1, 1, 0.
    expect_count "$1_m1/log.txt" "MAX DIMENSION idim_max=6 " 1 "$1 mode 1"
  fi
  return 0
}

g1_Lanczos="zvo_cisajs.dat";             g2_Lanczos="zvo_cisajscktalt.dat"
g1_CG="zvo_cisajs_eigen*.dat";           g2_CG="zvo_cisajscktalt_eigen*.dat"
g1_TPQ="zvo_cisajs_set*step*.dat";       g2_TPQ="zvo_cisajscktalt_set*step*.dat"
g1_TE="zvo_cisajs_step*.dat";            g2_TE="zvo_cisajscktalt_step*.dat"

for np in 1 2 4; do
  eval "run=\${MPIRUN${np}}"
  for c in pl e0; do
    for m in Lanczos CG TPQ cTPQ TE; do
      d="${c}_${m}_np${np}"
      make_case "${d}" "${c}" "${m}"
      if [ "${m}" = TE ]; then
        gs="${c}_Lanczos_np${np}_m0"
        solve "${d}" 0 "${run}" "${gs}"
        solve "${d}" 1 "${run}" "${gs}"
      else
        solve "${d}" 0 "${run}"
        solve "${d}" 1 "${run}"
      fi
      check_logs "${d}" "${np}" "${c}"
      case "${m}" in
        Lanczos) files="zvo_energy.dat ${g1_Lanczos} ${g2_Lanczos}" ;;
        CG) files="zvo_energy.dat ${g1_CG} ${g2_CG}" ;;
        TPQ|cTPQ) files="SS_rand*.dat Norm_rand*.dat Flct_rand*.dat ${g1_TPQ} ${g2_TPQ}" ;;
        TE) files="SS.dat Norm.dat Flct.dat ${g1_TE} ${g2_TE}" ;;
      esac
      set -f
      # shellcheck disable=SC2086
      compare_files "${d} mode 1 vs mode 0" "${d}_m1" "${d}_m0" ${files}
      case "${m}" in
        Lanczos|CG|TE)
          if [ "${np}" != 1 ]; then
            # shellcheck disable=SC2086
            compare_files "${d} mode 1 vs mode 0 on 1 process" "${d}_m1" "${c}_${m}_np1_m0" ${files}
          fi ;;
      esac
      set +f
    done
  done
done

# FullDiag with 1 process: MatvecMode 1 is used (expectation values).
for c in pl e0; do
  d="${c}_FullDiag_np1"
  make_case "${d}" "${c}" FullDiag
  solve "${d}" 0 "${MPIRUN1}"
  solve "${d}" 1 "${MPIRUN1}"
  check_logs "${d}" 1 "${c}"
  set -f
  compare_files "${d} mode 1 vs mode 0" "${d}_m1" "${d}_m0" \
    Eigenvalue.dat "zvo_phys*.dat" "zvo_cisajs_eigen*.dat" "zvo_cisajscktalt_eigen*.dat"
  set +f
done

# FullDiag with 4 processes (distributed solver): MatvecMode 1 is not used.
if [ "${HPHI_HAS_SCALAPACK}" = 1 ]; then
  for c in pl e0; do
    d="${c}_FullDiag_np4"
    make_case "${d}" "${c}" FullDiag
    printf 'Solver 1\n' >> "${d}/calcmod.def"
    solve "${d}" 0 "${MPIRUN4}"
    solve "${d}" 1 "${MPIRUN4}"
    expect_count "${d}_m0/log.txt" "MatvecMode 1" 0 "${d} mode 0"
    expect_count "${d}_m1/log.txt" \
      "MatvecMode reverts to 0 (MatvecMode 1 over MPI does not support FullDiag)" 1 "${d} mode 1"
    expect_count "${d}_m1/log.txt" "MatvecMode" 1 "${d} mode 1"
    expect_count "${d}_m1/log.txt" "${stored}" 0 "${d} mode 1"
    set -f
    compare_files "${d} mode 1 vs mode 0" "${d}_m1" "${d}_m0" \
      Eigenvalue.dat "zvo_phys*.dat" "zvo_cisajs_eigen*.dat" "zvo_cisajscktalt_eigen*.dat"
    # Only the eigenvalues: ScaLAPACK and LAPACK may choose different
    # eigenvectors in a degenerate subspace (e.g. <S^2> differs there).
    compare_files "${d} mode 1 vs 1 process" "${d}_m1" "${c}_FullDiag_np1_m0" Eigenvalue.dat
    set +f
  done
else
  echo "note FullDiag with 4 processes skipped (built without ScaLAPACK)"
fi

echo "MatvecMode 1 matches MatvecMode 0 with 1, 2 and 4 processes (Lanczos, CG, TPQ, cTPQ, TE, FullDiag)."
