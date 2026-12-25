#!/bin/sh
# Rank 1 alone sets the CSR limit or requests a collective self-check.
set -eu
export LC_ALL=C
hphi="$(pwd)/../src/HPhi"
work=$(mktemp -d ./matvec_csr_mpi_env.XXXXXXXX)
cd "$work"
cat > input.in <<'EOF'
model=Spin
lattice=chain
L=8
J=1
2Sz=0
method=CG
exct=1
outputmode=none
EOF
"$hphi" -sdry input.in > dry.log 2>&1 || { cat dry.log; exit 1; }
echo "MatvecMode 1" >> calcmod.def
cat > rank.sh <<'EOF'
set -eu
rank=${OMPI_COMM_WORLD_RANK:-${PMI_RANK:-${PMIX_RANK:-${MV2_COMM_WORLD_RANK:-}}}}
test -n "$rank" || { echo "Missing MPI rank environment variable"; exit 1; }
unset HPHI_MATVEC_CSR_MAX_MB HPHI_MATVEC_CSR_SELFCHECK
case "$1:$rank" in
    cap:1) export HPHI_MATVEC_CSR_MAX_MB=32 ;;
    check:1) export HPHI_MATVEC_CSR_SELFCHECK=1 ;;
    fallback:1) export HPHI_MATVEC_CSR_MAX_MB=0 ;;
    fallback:*) export HPHI_MATVEC_CSR_MAX_MB=32 ;;
    invalid:1) export HPHI_MATVEC_CSR_MAX_MB=bad ;;
esac
exec "$2" -e namelist.def
EOF

for mode in cap check fallback invalid; do
    mkdir "$mode"
    cp ./*.def "$mode/"
    (
        cd "$mode"
        status=0
        ${MPIRUN} sh ../rank.sh "$mode" "$hphi" > run.log 2>&1 || status=$?
        if [ "$mode" = invalid ]; then
            test "$status" -ne 0 && grep -q 'HPHI_MATVEC_CSR_MAX_MB must' run.log || exit 1
            exit 0
        fi
        test "$status" -eq 0 || exit 1
        if [ "$mode" = fallback ]; then
            grep -q 'would exceed the memory limit' run.log || exit 1
        else
            grep -q 'Hamiltonian stored as a sparse matrix' run.log || exit 1
        fi
        expected=0
        if [ "$mode" = check ]; then expected=1; fi
        test "$(grep -c 'MatvecMode 1 self-check:' run.log || true)" -eq "$expected" || exit 1
        awk '$1=="Energy" && ($2 + 3.65109340893713)^2 < 1e-20 {ok=1}
             END {exit !ok}' output/zvo_energy.dat
    ) || { cat "$mode/run.log"; exit 1; }
done
