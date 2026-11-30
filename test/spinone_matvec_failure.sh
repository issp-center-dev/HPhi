#!/bin/sh
set -eu

hphi=$(cd ../src && pwd)/HPhi
work=$(mktemp -d "$PWD/spinone_matvec_failure.XXXXXX")
cd "$work"

for method in CG Lanczos TPQ cTPQ; do
    mkdir "$method"
    cd "$method"
    cat > stan.in <<EOF
model = "SpinGC"
method = "$method"
lattice = "chain"
L = 3
2S = 2
J = 1.0
Gamma = 0.3
NumAve = 1
EOF
    "$hphi" -sdry stan.in > sdry.log 2>&1 || { cat sdry.log; exit 1; }

    if [ "$method" = CG ]; then
        mkdir valid
        cp ./*.def valid/
        (cd valid && ${MPIRUN:-} "$hphi" -e namelist.def > run.log 2>&1) ||
            { cat valid/run.log; exit 1; }
        # The spin-1 triangle has a singlet ground state at this field.
        awk '$1 == "Energy" && $2 > -3.00000001 && $2 < -2.99999999 {ok=1}
             END {exit !ok}' valid/output/zvo_energy.dat ||
            { cat valid/output/zvo_energy.dat; exit 1; }
        positions="0 4 12"
    else
        positions=4
    fi

    for rows in $positions; do
        mkdir "after-$rows"
        cp ./*.def "after-$rows/"
        cd "after-$rows"
        # Insert a Hermitian hopping pair among the 12 on-site field rows.
        awk -v rows="$rows" '
            $1 == "NTransfer" {$2 += 2}
            {print}
            NR == 5 + rows {print "0 0 1 0 0.4 0"; print "1 0 0 0 0.4 0"}
        ' ../trans.def > trans.def
        if ${MPIRUN:-} "$hphi" -e namelist.def > run.out 2> run.err; then
            echo "$method accepted intersite hopping after $rows field rows"
            cat run.out run.err
            exit 1
        fi
        # A second diagnostic on rank 0 means the solver tried another product.
        if [ "$(grep -Fc 'SpinGC Trans connects different sites' run.out)" != 1 ] ||
           ! grep -Fq 'Hamiltonian-vector product failed' run.err ||
           [ -s output/zvo_energy.dat ]; then
            echo "$method did not stop at the first failed product (after $rows rows)"
            cat run.out run.err
            exit 1
        fi
        if [ -f output/SS_rand0.dat ] &&
           grep -Eq '^[[:space:]]*[-+.0-9]' output/SS_rand0.dat; then
            echo "$method wrote thermal observables after the failed product"
            cat output/SS_rand0.dat
            exit 1
        fi
        cd ..
    done
    cd ..
done
