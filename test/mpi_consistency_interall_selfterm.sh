#!/bin/sh -e
# InterAll terms whose inter-process site appears only as a number operator
# (c^dag_k c_k or c_k c^dag_k), so that each term stays on its process.
# The coefficients are complex and differ from 1. The energies of Lanczos and
# CG with 4 processes are compared with a serial FullDiag, and the two-body
# Green functions of CG with those of a serial CG.
if [ -z "${MPIRUN}" ]; then echo "MPIRUN not set. Skipping."; exit 0; fi

rm -rf mpi_consistency_interall_selfterm
mkdir -p mpi_consistency_interall_selfterm
cd mpi_consistency_interall_selfterm
HPHI=$(cd ../../src && pwd)/HPhi
fail=0

# make DIR MODEL METHOD TERM
make_input() {
  rm -rf "$1"
  mkdir "$1"
  if [ "$2" = "Hubbard" ]; then sector="nelec = 3
2Sz = 1"; else sector="mu = 0.9
h = 0.37"; fi
  cat > "$1/stan.in" <<END
model = "$2"
method = "$3"
lattice = "chain"
L = 4
t = 1.0
U = 4.0
V = 0.7
exct = 1
${sector}
END
  (cd "$1"; ${MPIRUNFC} "${HPHI}" -sdry stan.in > dry.log 2>&1)
  case "$4" in
    # c^dag_0 c_1 n_3
    number_last)  a="0 0 1 0 3 0 3 0"; b="3 0 3 0 1 0 0 0" ;;
    # n_3 c^dag_0 c_1
    number_first) a="3 0 3 0 0 0 1 0"; b="1 0 0 0 3 0 3 0" ;;
    # c^dag_3 c_0 c^dag_1 c_3
    outer)        a="3 0 0 0 1 0 3 0"; b="3 0 1 0 0 0 3 0" ;;
    # c^dag_0 c_3 c^dag_3 c_1
    inner)        a="0 0 3 0 3 0 1 0"; b="1 0 3 0 3 0 0 0" ;;
  esac
  cat > "$1/interall.def" <<END
========================
NInterAll 2
========================
========================
========================
$a  0.6  0.8
$b  0.6 -0.8
END
  if grep -qi "interall" "$1/namelist.def"; then
    echo "Error: InterAll is already in namelist.def"; exit 1
  fi
  echo "InterAll  interall.def" >> "$1/namelist.def"
  cat > "$1/greentwo.def" <<END
========================
NCisAjsCktAltDC 4
========================
========================
========================
0 0 1 0 3 0 3 0
3 0 3 0 0 0 1 0
3 0 0 0 1 0 3 0
0 0 3 0 3 0 1 0
END
  grep -qi "TwoBodyG *greentwo.def" "$1/namelist.def" ||
    echo "TwoBodyG  greentwo.def" >> "$1/namelist.def"
}

energy() { awk '$1=="Energy"{print $2; exit}' "$1"; }

for model in Hubbard HubbardGC; do
  for term in number_last number_first outer inner; do
    d="${model}_${term}"
    make_input "${d}_fd" ${model} FullDiag ${term}
    (cd "${d}_fd"; ${MPIRUNFC} "${HPHI}" -e namelist.def > run.log 2>&1)
    ref=$(awk 'NF==2{print $2; exit}' "${d}_fd/output/Eigenvalue.dat")
    # The comparison of Green functions needs a non-degenerate ground state.
    if ! awk 'NF==2{e[++n]=$2} END{exit !(n>1 && e[2]-e[1]>1e-3)}' \
         "${d}_fd/output/Eigenvalue.dat"; then
      echo "FAIL degenerate ground state: ${model} ${term}"; fail=1
    fi
    make_input "${d}_cg1" ${model} CG ${term}
    (cd "${d}_cg1"; ${MPIRUNFC} "${HPHI}" -e namelist.def > run.log 2>&1)
    for method in Lanczos CG; do
      w="${d}_${method}4"
      make_input "${w}" ${model} ${method} ${term}
      if ! (cd "${w}" && ${MPIRUN} "${HPHI}" -e namelist.def > run.log 2>&1); then
        echo "FAIL run ${w}"; tail -n 5 "${w}/run.log"; fail=1
      fi
      e=""
      [ -f "${w}/output/zvo_energy.dat" ] && e=$(energy "${w}/output/zvo_energy.dat")
      if [ -n "${e}" ] && [ -n "${ref}" ] && awk -v a="${e}" -v b="${ref}" \
         'BEGIN{d=a-b; exit !(d<1e-6 && d>-1e-6)}'; then r=ok; else r=FAIL; fail=1; fi
      echo "${r} energy ${model} ${term} ${method}: ${e} (FullDiag ${ref})"
    done
    g1=$(ls "${d}_cg1"/output/zvo_cisajscktalt*.dat 2>/dev/null | head -n 1)
    g4=$(ls "${d}_CG4"/output/zvo_cisajscktalt*.dat 2>/dev/null | head -n 1)
    if [ -n "${g1}" ] && [ -n "${g4}" ] && paste "${g1}" "${g4}" | awk '
       {n++; a=$9-$19; b=$10-$20; if(NF!=20 || a*a+b*b>1e-8) bad=1}
       END{exit !(n==4 && !bad)}'; then r=ok; else r=FAIL; fail=1; fi
    echo "${r} green ${model} ${term}"
  done
done
exit ${fail}
