#!/bin/sh -e
# Canonical S=1/2 Spin with MPI: the basis lists of partner processes are
# kept in memory instead of being sent with every H|v> (default), and
# HPHI_MPI_NOBASISCACHE=1 restores the old exchange. Both paths must give the
# same results, including a spectrum calculation, where the basis is rebuilt.
# The chain has 8 sites; with 4 processes sites 6 and 7 are in the
# inter-process region and are bonded (terms with both sites there), and
# sites 7-0 and 6-5 give terms with one site there.

test_dir=$(CDPATH= cd "$(dirname "$0")" && pwd)

if [ -z "${MPIRUN}" ]; then
    echo "Error: MPIRUN is not set (e.g. MPIRUN=\"mpirun -np 4\")."
    exit 1
fi

mkdir -p mpi_spin_partner_basis/
cd mpi_spin_partner_basis
rm -rf cache nocache serial

fail=0

common() {
    cat <<EOF
model = "Spin"
lattice = "chain"
L = 8
Jx = 1.0
Jy = 1.0
Jz = 0.7
J' = 0.4
2Sz = 0
EOF
}

# run DIR ENV... : run all calculations in DIR with the given environment
run() {
    dir=$1; shift
    mkdir -p "$dir"
    (
        cd "$dir"
        { common; cat <<EOF
method = "CG"
EigenVecIO = "out"
SpectrumQW = 0.5
NOmega = 4
OmegaIm = 0.5
EOF
        } > cg.in
        env "$@" ${MPIRUN_THIS} ../../../src/HPhi -s cg.in > cg.log
        cp output/zvo_energy.dat cg_energy.dat
        cp output/zvo_cisajscktalt_eigen0.dat cg_green2.dat

        { cat cg.in; echo 'CalcSpec = "Normal"'; echo 'SpectrumType = "S+S-"'; } > spec.in
        env "$@" ${MPIRUN_THIS} ../../../src/HPhi -s spec.in > spec.log
        cp output/zvo_DynamicalGreen.dat spec_green.dat

        { common; echo 'method = "Lanczos"'; } > lz.in
        env "$@" HPHI_MPI_NOBATCH=1 ${MPIRUN_THIS} ../../../src/HPhi -s lz.in > lz.log
        cp output/zvo_energy.dat lz_energy.dat

        { common; echo 'method = "TPQ"'; echo 'Lanczos_max = 5'; echo 'NumAve = 1'; } > tpq.in
        env "$@" ${MPIRUN_THIS} ../../../src/HPhi -s tpq.in > tpq.log
        cp output/SS_rand0.dat tpq_ss.dat
    )
}

MPIRUN_THIS="${MPIRUN}"
run cache HPHI_TEST_DUMMY=1
run nocache HPHI_MPI_NOBASISCACHE=1

if ! grep -q "basis lists of partner processes are kept in memory" cache/cg.log; then
    echo "FAIL: the default run does not report keeping the partner basis lists"
    fail=1
fi
if grep -q "basis lists of partner processes are kept in memory" nocache/cg.log; then
    echo "FAIL: HPHI_MPI_NOBASISCACHE=1 still keeps the partner basis lists"
    fail=1
fi

python3 "$test_dir/compare_spin_partner_basis.py" cache nocache || fail=1

if [ $fail -ne 0 ]; then
    echo "mpi_spin_partner_basis FAILED"
    exit 1
fi
echo "mpi_spin_partner_basis PASSED"
