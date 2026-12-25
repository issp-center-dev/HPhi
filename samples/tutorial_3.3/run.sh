#!/bin/sh
set -e
# 1. ground state at U = 4 (the initial state)
"$1" -s stan1.in
# 2. input files of the time evolution after the quench of U (standard mode,
#    dry run): time step 0.2, 50 steps
"$1" -sdry stan2.in
# 3. Taylor expansion of the order ExpandCoef = 10 (the default of the
#    standard mode): the time step is too long for this order
"$1" -e namelist.def
cp output/Norm.dat output/Norm_taylor.dat
cp output/SS.dat output/SS_taylor.dat
# 4. Krylov subspace method (TEKrylovDim > 0 in ModPara) with the same time
#    step. The cost of each step is written to output/TEKrylov.dat.
cat modpara.def > modpara_krylov.def
cat >> modpara_krylov.def <<END
TEKrylovDim    20
TEKrylovTol    1e-12
END
sed -e 's/modpara.def/modpara_krylov.def/' namelist.def > namelist_krylov.def
"$1" -e namelist_krylov.def
cp output/Norm.dat output/Norm_krylov.dat
cp output/SS.dat output/SS_krylov.dat
cp output/TEKrylov.dat output/TEKrylov_dt0.2.dat
# 5. Krylov subspace method with the time step 0.5 (20 steps): each time step
#    costs more products with the Hamiltonian, the whole evolution fewer
"$1" -sdry stan3.in
cat >> modpara.def <<END
TEKrylovDim    20
TEKrylovTol    1e-12
END
"$1" -e namelist.def
cp output/Norm.dat output/Norm_krylov_dt0.5.dat
cp output/SS.dat output/SS_krylov_dt0.5.dat
cp output/TEKrylov.dat output/TEKrylov_dt0.5.dat
# 6. reference: Taylor expansion of the order 10 with the time step 0.05 (200
#    steps). (A new run with the Taylor expansion removes output/TEKrylov.dat:
#    it was copied above.)
"$1" -s stan4.in
cp output/Norm.dat output/Norm_taylor_dt0.05.dat
cp output/SS.dat output/SS_taylor_dt0.05.dat
# 7. summary: deviation of the norm from one (a check of the Taylor expansion
#    only: with the Krylov subspace method it is one whatever the tolerance is),
#    change of the energy after the quench (rows of t > 0), double occupancy at
#    the last time, and the products with the Hamiltonian (ExpandCoef per step
#    for the Taylor expansion)
for run in taylor_dt0.05 taylor krylov krylov_dt0.5; do
  paste output/Norm_${run}.dat output/SS_${run}.dat | awk -v run=${run} '
    $1 != "#" { d = $2 - 1; if (d < 0) d = -d; if (d > n) n = d
                if ($3 == 1) e0 = $5
                if ($3 >= 1) { d = $5 - e0; if (d < 0) d = -d; if (d > e) e = d }
                t = $1; dbl = $7 }
    END { printf "%-14s max |norm - 1| = %.1e, max change of the energy = %.1e, doublon(t = %g) = %.10f\n",
                 run, n, e, t, dbl }'
done
for dt in 0.2 0.5; do
  awk -v dt=${dt} '$1 != "#" { p += $2; s += $3; if ($5 > 0) n++ }
    END { printf "Krylov, dt = %s: %d products with the Hamiltonian in %d steps (%.1f per step), %d sub-steps\n",
                 dt, p, n, p / n, s }' output/TEKrylov_dt${dt}.dat
done
