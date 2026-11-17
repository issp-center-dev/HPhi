#!/bin/sh
set -e

# matvec_csr_equiv: "MatvecMode 1" (the Hamiltonian is built once as a sparse
# CSR matrix and every H|v> is a sparse matrix-vector product) must give the
# same results as the default "MatvecMode 0" (on-the-fly multiplication).
# Each case solves the SAME problem twice, with "MatvecMode 0" and
# "MatvecMode 1" appended to calcmod.def, and compares every number of the
# main output files (tolerance 1e-8). It also checks
#   - the INFO line that says which multiplication was used,
#   - the fallback to on-the-fly multiplication when the stored matrix does
#     not fit under the memory limit (HPHI_MATVEC_CSR_MAX_MB),
#   - that a value outside 0..1 is rejected,
#   - that the stored matrix is the same with 4 threads,
#   - the INFO line for unsupported runs (symmetry basis, spectrum).
# Single process only (MatvecMode 1 reverts to 0 for nproc > 1).

LC_ALL=C; export LC_ALL

testname="matvec_csr_equiv"
hphi="$(pwd)/../src/HPhi"
tol="0.00000001"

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

# make_case DIR: write the def files for the stan.in given on stdin.
make_case() {
  mkdir -p "$1"
  cat > "$1/stan.in"
  (cd "$1" && run_hphi log_sdry.txt "${hphi}" -sdry stan.in)
}

# add_interall DIR: append an InterAll file (given on stdin) to DIR.
add_interall() {
  cat > "$1/interall.def"
  printf '    InterAll  interall.def\n' >> "$1/namelist.def"
}

# solve DIR MODE: copy DIR to DIR_mMODE, set MatvecMode MODE and run HPhi.
solve() {
  src="$1"
  mode="$2"
  dst="${src}_m${mode}"
  rm -rf "${dst}"
  cp -r "${src}" "${dst}"
  printf 'MatvecMode %s\n' "${mode}" >> "${dst}/calcmod.def"
  (cd "${dst}" && run_hphi log.txt "${hphi}" -e namelist.def)
}

# compare_numbers LABEL A B: every numeric field of A and B, in order, must
# agree within tol (and the files must have the same number of fields).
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

expect_line() {
  grep -q "$2" "$1" || { cat "$1" >&2; fail "$3: expected \"$2\" in $1"; }
}

reject_line() {
  if grep -q "$2" "$1"; then cat "$1" >&2; fail "$3: unexpected \"$2\" in $1"; fi
}

stored="MatvecMode 1: Hamiltonian stored as a sparse matrix"
fallback="MatvecMode 1: the stored matrix would exceed the memory limit"

# ---- 1. Hubbard (Sz conserved) + complex InterAll, Lanczos ----
make_case hub_lanczos <<EOF
model = "Hubbard"
method = "Lanczos"
lattice = "chain"
L = 4
t = 1.0
U = 4.0
V = 0.5
nelec = 4
2Sz = 0
initial_iv = 1
EOF
add_interall hub_lanczos <<EOF
========================
NInterAll 2
========================
========zInterAll=======
========================
3 0 0 0 1 1 1 1 0.3700000000000000 0.1100000000000000
1 1 1 1 0 0 3 0 0.3700000000000000 -0.1100000000000000
EOF
solve hub_lanczos 0
solve hub_lanczos 1
reject_line hub_lanczos_m0/log.txt "MatvecMode 1" "hub_lanczos mode 0"
expect_line hub_lanczos_m1/log.txt "${stored}" "hub_lanczos mode 1"
compare_numbers "hub_lanczos energy" hub_lanczos_m0/output/zvo_energy.dat hub_lanczos_m1/output/zvo_energy.dat

# ---- 1b. Larger Hubbard (dimension 4900): several OpenMP chunks in the
#          parallel row sort of the stored matrix ----
make_case hub_large <<EOF
model = "Hubbard"
method = "Lanczos"
lattice = "chain"
L = 8
t = 1.0
t' = 0.3
U = 4.0
V = 0.5
nelec = 8
2Sz = 0
initial_iv = 1
EOF
add_interall hub_large <<EOF
========================
NInterAll 4
========================
========zInterAll=======
========================
3 0 0 0 1 1 1 1 0.3700000000000000 0.1100000000000000
1 1 1 1 0 0 3 0 0.3700000000000000 -0.1100000000000000
5 1 2 1 6 0 4 0 0.2100000000000000 0.0500000000000000
4 0 6 0 2 1 5 1 0.2100000000000000 -0.0500000000000000
EOF
solve hub_large 0
solve hub_large 1
expect_line hub_large_m1/log.txt "${stored}" "hub_large mode 1"
compare_numbers "hub_large energy" hub_large_m0/output/zvo_energy.dat hub_large_m1/output/zvo_energy.dat

# ---- 2. Hubbard (N conserved) + spin-flip InterAll, CG with 3 states ----
make_case hub_ncond_cg <<EOF
model = "Hubbard"
method = "CG"
lattice = "chain"
L = 4
t = 1.0
U = 2.0
ncond = 4
exct = 3
initial_iv = 1
EOF
add_interall hub_ncond_cg <<EOF
========================
NInterAll 2
========================
========zInterAll=======
========================
0 0 0 1 1 1 1 0 0.1700000000000000 0.0300000000000000
1 0 1 1 0 1 0 0 0.1700000000000000 -0.0300000000000000
EOF
solve hub_ncond_cg 0
solve hub_ncond_cg 1
expect_line hub_ncond_cg_m1/log.txt "${stored}" "hub_ncond_cg mode 1"
compare_numbers "hub_ncond_cg energies" hub_ncond_cg_m0/output/zvo_energy.dat hub_ncond_cg_m1/output/zvo_energy.dat

# ---- 3. Heisenberg chain (canonical Spin), Lanczos ----
make_case spin_lanczos <<EOF
model = "Spin"
method = "Lanczos"
lattice = "chain"
L = 8
J = 1.0
2Sz = 0
initial_iv = 1
EOF
solve spin_lanczos 0
solve spin_lanczos 1
expect_line spin_lanczos_m1/log.txt "${stored}" "spin_lanczos mode 1"
compare_numbers "spin_lanczos energy" spin_lanczos_m0/output/zvo_energy.dat spin_lanczos_m1/output/zvo_energy.dat

# ---- 4. SpinGC in a field, TPQ (same random vector in both runs) ----
make_case spingc_tpq <<EOF
model = "SpinGC"
method = "TPQ"
lattice = "chain"
L = 6
J = 1.0
h = 0.3
Gamma = 0.2
NumAve = 1
Lanczos_max = 20
EOF
solve spingc_tpq 0
solve spingc_tpq 1
expect_line spingc_tpq_m1/log.txt "${stored}" "spingc_tpq mode 1"
compare_numbers "spingc_tpq SS" spingc_tpq_m0/output/SS_rand0.dat spingc_tpq_m1/output/SS_rand0.dat

# ---- 5. Hubbard, FullDiag (eigenvalues and the energy/fluctuation output) ----
make_case hub_fulldiag <<EOF
model = "Hubbard"
method = "FullDiag"
lattice = "chain"
L = 3
t = 1.0
U = 3.0
nelec = 3
2Sz = 1
EOF
solve hub_fulldiag 0
solve hub_fulldiag 1
expect_line hub_fulldiag_m1/log.txt "${stored}" "hub_fulldiag mode 1"
compare_numbers "hub_fulldiag eigenvalues" hub_fulldiag_m0/output/Eigenvalue.dat hub_fulldiag_m1/output/Eigenvalue.dat
phys=$(cd hub_fulldiag_m0/output && ls zvo_phys*.dat | head -1)
[ -n "${phys}" ] || fail "hub_fulldiag: no zvo_phys*.dat"
compare_numbers "hub_fulldiag ${phys}" "hub_fulldiag_m0/output/${phys}" "hub_fulldiag_m1/output/${phys}"

# ---- 6. Memory limit: falls back to on-the-fly multiplication ----
HPHI_MATVEC_CSR_MAX_MB=0; export HPHI_MATVEC_CSR_MAX_MB
rm -rf hub_limit
cp -r hub_lanczos hub_limit
solve hub_limit 1
unset HPHI_MATVEC_CSR_MAX_MB
expect_line hub_limit_m1/log.txt "${fallback}" "hub_limit"
reject_line hub_limit_m1/log.txt "${stored}" "hub_limit"
compare_numbers "hub_limit energy" hub_lanczos_m0/output/zvo_energy.dat hub_limit_m1/output/zvo_energy.dat

# ---- 7. A value outside 0..1 is rejected ----
rm -rf hub_bad
cp -r hub_lanczos hub_bad
printf 'MatvecMode 2\n' >> hub_bad/calcmod.def
if (cd hub_bad && "${hphi}" -e namelist.def > log.txt 2>&1); then
  fail "MatvecMode 2 was accepted"
fi

# ---- 7b. The stored matrix holds no zero entries ----
# Its number of nonzeros (INFO line) must equal the number of nonzero
# elements of the same Hamiltonian written by FullDiag with OutputHam 1
# (lower triangle of a Hermitian matrix in zvo_Ham.dat).
check_nnz() {
  case_dir="$1"
  rm -rf "${case_dir}_ham"
  cp -r "${case_dir}" "${case_dir}_ham"
  sed -e 's/^CalcType .*/CalcType 2/' -e 's/^OutputHam .*/OutputHam 1/' \
    "${case_dir}_ham/calcmod.def" > "${case_dir}_ham/calcmod.tmp"
  mv "${case_dir}_ham/calcmod.tmp" "${case_dir}_ham/calcmod.def"
  (cd "${case_dir}_ham" && run_hphi log.txt "${hphi}" -e namelist.def)
  want=$(awk 'NR > 2 { if ($1 == $2) d++; else o++ } END { print d + 2 * o }' \
    "${case_dir}_ham/output/zvo_Ham.dat")
  got=$(sed -n 's/.*stored as a sparse matrix (dimension [0-9]*, \([0-9]*\) nonzeros.*/\1/p' \
    "${case_dir}_m1/log.txt")
  [ -n "${got}" ] || fail "${case_dir}: no nonzero count in ${case_dir}_m1/log.txt"
  [ "${got}" = "${want}" ] || fail "${case_dir}: stored ${got} nonzeros, Hamiltonian has ${want}"
}
check_nnz spin_lanczos
check_nnz spingc_tpq
check_nnz hub_lanczos

# ---- 7c. The stored matrix does not depend on the number of threads ----
# The element enumeration runs in parallel over the basis states. With 4
# threads the matrix must still be stored (an inconsistent count between the
# counting and filling passes would revert to on-the-fly multiplication),
# hold exactly the nonzeros of the FullDiag Hamiltonian, and give the same
# energies as mode 0.
for c in hub_large hub_ncond_cg; do
  rm -rf "${c}_t4"
  cp -r "${c}" "${c}_t4"
  (OMP_NUM_THREADS=4; export OMP_NUM_THREADS; solve "${c}_t4" 1)
  expect_line "${c}_t4_m1/log.txt" "${stored}" "${c} with 4 threads"
  check_nnz "${c}_t4"
  compare_numbers "${c} energy, 4 threads" "${c}_m0/output/zvo_energy.dat" "${c}_t4_m1/output/zvo_energy.dat"
done

# ---- 8. Symmetry basis (TransSym): reverts to 0 with an INFO line ----
reverts="MatvecMode reverts to 0"
mkdir -p sym_chain
(
cd sym_chain
cat > calcmod.def <<EOF
CalcType 0
CalcModel 1
OutputMode 0
CalcEigenVec 0
InitialVecType 0
OutputEigenVec 0
InputEigenVec 0
OutputHam 0
InputHam 0
ReStart 0
CalcSpec 0
MatvecMode 1
EOF
cat > modpara.def <<EOF
--------------------
Model_Parameters 0
--------------------
--------------------
--------------------
CDataFileHead zvo
CParaFileHead zqp
--------------------
Nsite 6
2Sz 0
Lanczos_max 20
initial_iv -1
exct 1
LanczosEps 12
LanczosTarget 1
LargeValue 50
EOF
{
printf '================\nNlocalSpin 6\n================\n========i_1LocSpn ======\n================\n'
for s in 0 1 2 3 4 5; do printf '%d 1\n' "${s}"; done
} > locspn.def
{
printf '================\nNExchange 6\n================\n========i_j_J ======\n================\n'
for s in 0 1 2 3 4 5; do printf '%d %d 1.0\n' "${s}" $(((s + 1) % 6)); done
} > exchange.def
{
printf '=============================================\nNQPTrans          6\n'
printf '=============================================\n======== TrIdx_TrWeight_and_TrIdx_i_xi ======\n'
printf '=============================================\n'
for op in 0 1 2 3 4 5; do printf '%d 1.0\n' "${op}"; done
for op in 0 1 2 3 4 5; do
  for s in 0 1 2 3 4 5; do printf '%d %d %d 1\n' "${op}" "${s}" $(((s + op) % 6)); done
done
} > qptransidx.def
printf 'CalcMod calcmod.def\nModPara modpara.def\nLocSpin locspn.def\nExchange exchange.def\nTransSym qptransidx.def\n' > namelist.def
run_hphi log.txt "${hphi}" -e namelist.def
)
expect_line sym_chain/log.txt "${reverts} (the symmetry basis" "sym_chain"
reject_line sym_chain/log.txt "${stored}" "sym_chain"

# ---- 9. Spectrum (CalcSpec): reverts to 0 with an INFO line ----
make_case spec_gs <<EOF
model = "Spin"
method = "CG"
lattice = "chain"
L = 6
J = 1.0
2Sz = 0
EigenVecIO = out
EOF
(cd spec_gs && run_hphi log.txt "${hphi}" -e namelist.def)
(
cd spec_gs
cat > stan_spec.in <<EOF
model = "Spin"
method = "CG"
lattice = "chain"
L = 6
J = 1.0
2Sz = 0
CalcSpec = "Normal"
SpectrumType = "SzSz"
SpectrumQW = 0.5
NOmega = 5
OmegaIm = 1.0
EOF
run_hphi log_sdry_spec.txt "${hphi}" -sdry stan_spec.in
printf 'MatvecMode 1\n' >> calcmod.def
run_hphi log_spec.txt "${hphi}" -e namelist.def
)
expect_line spec_gs/log_spec.txt "${reverts} (CalcSpec is not supported)" "spec"
reject_line spec_gs/log_spec.txt "${stored}" "spec"

echo "MatvecMode 1 matches MatvecMode 0 (Lanczos, CG, TPQ, FullDiag; Hubbard, Spin, SpinGC)."
