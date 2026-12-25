#!/bin/sh
set -e

# matvec_csr_mpi_twosite_np8: MatvecMode 1 (stored sparse Hamiltonian) with
# 8 MPI processes on a chain whose process sites are bonded to each other.
#
# Model: S=1/2 XXZ chain (Jx = Jy = 1, Jz = 0.7, second neighbour J' = 0.4,
# periodic), 2Sz = 1, plus a Hund term on sites 1 and 4 that removes the
# reflection degeneracy of the ground state. The chain has 9 sites: with 8
# processes the sites 6, 7 and 8 are the process sites, and with nearest and
# second-neighbour bonds a periodic chain of 8 sites has no three sites of
# which no two are bonded (the renumbered input below needs three).
#   - "plain": the sites 6, 7, 8 are bonded to each other (6-7, 7-8, 6-8),
#     so there are terms with both sites on the process bits; the partner
#     masks are the three single bits and the three pairs (6 partners);
#   - "ia": the same with the exchange part as InterAll (complex phases, both
#     orders of the sites) plus diagonal InterAll terms on the process sites;
#   - "renum": "plain" with its sites renumbered so that the sites 0, 3, 6
#     (no two of them bonded) become the process sites 6, 7, 8: the
#     remaining sites keep their order and take 0..5, the chosen ones take
#     6, 7, 8 in the given order (as in a renumbering that moves chosen sites
#     to the process bits). Only one-site partners remain (3 partners).
# For each case:
#   - the stored-matrix line appears once and nothing falls back;
#   - with HPHI_MATVEC_CSR_SELFCHECK=1 |H v (stored) - H v (on the fly)| and
#     |prdct difference| are < 1e-12, also with HPHI_MPI_NOBASISCACHE=1;
#   - energy and one- and two-body Green functions equal MatvecMode 0 with 8
#     processes and with 1 process (tolerance 1e-10), and MatvecMode 1 with
#     1 process equals MatvecMode 0 with 1 process;
#   - the partner-block line reports 6 (plain, ia) and 3 (renum) partners.
# The energies of "plain" and "renum" (the same Hamiltonian) agree.
# Needs MPIRUN with 8 processes (registered as exact:8).

LC_ALL=C; export LC_ALL

NP=8
testname="matvec_csr_mpi_twosite_np8"
hphi="$(pwd)/../src/HPhi"
tol="0.0000000001"

if [ -z "${MPIRUN}" ]; then
  echo "Error: MPIRUN is not set (needs ${NP} processes)." >&2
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
  # The two-body output has ten decimal places. Binary subtraction can turn
  # 0.1734004433 - 0.1734004432 into a value slightly greater than 1e-10.
  python3 -B - "$label" "$tol" "$2" "$3" <<'PY'
from decimal import Decimal, InvalidOperation
from pathlib import Path
import sys

label, tol, left, right = sys.argv[1:]
a, b = (Path(path).read_text().split() for path in (left, right))
if len(a) != len(b):
    sys.exit(f"{label}: {len(a)} vs {len(b)} fields")

energy = Path(left).name == "zvo_energy.dat"
diffs = []
for i, (x, y) in enumerate(zip(a, b), start=1):
    if energy and x == y and x in ("Energy", "Doublon", "Sz"):
        continue
    try:
        u, v = Decimal(x), Decimal(y)
    except InvalidOperation:
        sys.exit(f"{label}: invalid or mismatching field {i}: {x} vs {y}")
    if not (u.is_finite() and v.is_finite()):
        sys.exit(f"{label}: non-finite value at field {i}")
    diffs.append(abs(u - v))

if not diffs:
    sys.exit(f"{label}: no numeric data")
maximum = max(diffs)
if maximum > Decimal(tol):
    sys.exit(f"{label}: max diff {maximum}")
print(f"ok   {label}: max diff {maximum}")
PY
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

# def_file DIR KEY: file name of KEY in DIR/namelist.def (empty if absent).
def_file() {
  awk -v k="$2" '$1 == k { print $2 }' "$1/namelist.def"
}

# make_case DIR VARIANT: standard-mode input, then def edits (VARIANT ex | ia).
make_case() {
  dir="$1"
  mkdir -p "${dir}"
  cat > "${dir}/stan.in" <<EOT
model = "Spin"
method = "Lanczos"
lattice = "chain"
L = 9
Jx = 1.0
Jy = 1.0
Jz = 0.7
J' = 0.4
2Sz = 1
initial_iv = 1
EOT
  (cd "${dir}" && run_hphi log_sdry.txt "${hphi}" -sdry stan.in)
  for f in exchange.def coulombinter.def hund.def locspn.def greenone.def greentwo.def namelist.def; do
    [ -s "${dir}/${f}" ] || fail "${dir}: ${f} not written"
  done
  printf '    1     4       0.300000000000000\n' >> "${dir}/hund.def"
  set_count "${dir}/hund.def"
  if [ "$2" = "ia" ]; then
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
    # Diagonal terms with both sites, or one site, on the process bits, and
    # a same-site product on a process site.
    cat >> "${dir}/ia_body" <<EOT
8 0 8 0 2 1 2 1 0.35 0.0
7 1 7 1 8 0 8 0 -0.27 0.0
6 1 6 1 4 0 4 0 0.21 0.0
8 0 8 1 8 1 8 0 0.45 0.0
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
  fi
}

# permute DIR S1,S2,...: renumber the sites so that the chosen sites become
# the highest indices (the last chosen one is Nsite-1), the others keeping
# their order. Fails if an Exchange, CoulombInter or Hund bond joins two
# chosen sites. Site columns: Exchange/CoulombInter/Hund 1 2, LocSpin 1
# (rows sorted again), Trans and OneBodyG 1 3, TwoBodyG and InterAll 1 3 5 7.
permute() {
  dir="$1"
  lsf=$(def_file "${dir}" LocSpin)
  nsite=$(awk 'NR > 5 && NF > 0 { n++ } END { print n + 0 }' "${dir}/${lsf}")
  awk -v n="${nsite}" -v ch="$2" 'BEGIN {
      m = split(ch, c, ","); for (i = 1; i <= m; i++) isc[c[i] + 0] = 1
      k = 0
      for (i = 0; i < n; i++) if (!(i in isc)) printf "%d %d\n", i, k++
      for (i = 1; i <= m; i++) printf "%d %d\n", c[i], k++
    }' > "${dir}/site_map"
  for key in Exchange CoulombInter Hund; do
    f=$(def_file "${dir}" "${key}")
    [ -n "${f}" ] || continue
    awk -v ch="$2" -v f="${f}" 'BEGIN { m = split(ch, c, ","); for (i = 1; i <= m; i++) isc[c[i] + 0] = 1 }
      NR > 5 && NF > 0 && (($1 + 0) in isc) && (($2 + 0) in isc) { printf "%s: bond %d-%d joins chosen sites\n", f, $1, $2; bad = 1 }
      END { exit bad }' "${dir}/${f}" || fail "${dir}: chosen sites share bonds"
  done
  for key in Exchange CoulombInter Hund LocSpin Trans OneBodyG TwoBodyG InterAll; do
    f=$(def_file "${dir}" "${key}")
    [ -n "${f}" ] || continue
    case "${key}" in
      Exchange|CoulombInter|Hund) cols="1 2" ;;
      LocSpin) cols="1" ;;
      Trans|OneBodyG) cols="1 3" ;;
      TwoBodyG|InterAll) cols="1 3 5 7" ;;
    esac
    awk -v cols="${cols}" '
      NR == FNR { map[$1] = $2; next }
      FNR <= 5 { print; next }
      NF == 0 { next }
      {
        nc = split(cols, c, " ")
        for (k = 1; k <= nc; k++) $(c[k]) = map[$(c[k]) + 0]
        print
      }' "${dir}/site_map" "${dir}/${f}" > "${dir}/${f}.tmp"
    if [ "${key}" = "LocSpin" ]; then
      { head -5 "${dir}/${f}.tmp"; tail -n +6 "${dir}/${f}.tmp" | sort -n -k1,1; } > "${dir}/${f}.tmp2"
      mv "${dir}/${f}.tmp2" "${dir}/${f}.tmp"
    fi
    mv "${dir}/${f}.tmp" "${dir}/${f}"
  done
  awk '$1 != "PairExcitation" && $1 != "SpectrumVec"' "${dir}/namelist.def" > "${dir}/namelist.tmp"
  mv "${dir}/namelist.tmp" "${dir}/namelist.def"
  rm -f "${dir}/site_map"
}

# solve CASE MODE TAG RUNNER: copy CASE to CASE_mMODETAG, set MatvecMode, run.
solve() {
  dst="$1_m$2$3"
  rm -rf "${dst}"
  cp -r "$1" "${dst}"
  printf 'MatvecMode %s\n' "$2" >> "${dst}/calcmod.def"
  case "$3" in
    s) HPHI_MATVEC_CSR_SELFCHECK=1; export HPHI_MATVEC_CSR_SELFCHECK ;;
    c) HPHI_MATVEC_CSR_SELFCHECK=1; HPHI_MPI_NOBASISCACHE=1
       export HPHI_MATVEC_CSR_SELFCHECK HPHI_MPI_NOBASISCACHE ;;
  esac
  (cd "${dst}" && run_hphi log.txt $4 "${hphi}" -e namelist.def)
  unset HPHI_MATVEC_CSR_SELFCHECK HPHI_MPI_NOBASISCACHE
}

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

# partners DIR: the number from the partner-block line (which must appear once).
partners() {
  expect_count "$1/log.txt" "MatvecMode 1 over MPI: .* partner blocks per rank (max)" 1 "$1 partner line" >&2
  sed -n 's/.*MatvecMode 1 over MPI: \([0-9]*\) partner blocks per rank (max).*/\1/p' "$1/log.txt"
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

make_case plain ex
make_case ia ia
make_case renum ex
permute renum 0,3,6
# Sanity: the renumbered chain has no bond between the process sites 6, 7, 8
# and the plain one has all three.
nb() { awk 'NR > 5 && NF > 0 && $1 >= 6 && $2 >= 6 { n++ } END { print n + 0 }' "$1/exchange.def"; }
[ "$(nb renum)" = "0" ] || fail "renum: bonds between process sites remain"
[ "$(nb plain)" = "3" ] || fail "plain: expected 3 bonds between process sites, got $(nb plain)"

check_eligible plain
check_eligible ia
check_eligible renum

np_plain=$(partners plain_m1n)
np_ia=$(partners ia_m1n)
np_renum=$(partners renum_m1n)
echo "partner blocks per rank: plain ${np_plain}, ia ${np_ia}, renum ${np_renum}"
[ "${np_plain}" = "6" ] || fail "plain: expected 6 partner blocks, got '${np_plain}'"
[ "${np_ia}" = "6" ] || fail "ia: expected 6 partner blocks, got '${np_ia}'"
[ "${np_renum}" = "3" ] || fail "renum: expected 3 partner blocks, got '${np_renum}'"
[ "${np_renum}" -lt "${np_plain}" ] || fail "the renumbered input does not have fewer partner blocks"
compare_numbers "plain vs renum energy" plain_m0p1/output/zvo_energy.dat renum_m1n/output/zvo_energy.dat

echo "MatvecMode 1 with ${NP} MPI processes agrees with on-the-fly H|v> for two-site inter-process terms."
