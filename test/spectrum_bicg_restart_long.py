"""Larger numerical regression for the BiCG CalcSpec 4 continuation.

Eight-site half-filled Hubbard chain, n_up(0), eta=.03, 150 saved steps.
Like the six-site part of spectrum_bicg_restart.py (which is in the default
test run) this exposes the lost bra projections after the loss of
biorthogonality, on a larger space. Independent dense ED uses a 4900 x 4900
matrix. Requires NumPy, roughly 1 GB RAM and half a minute; MPIRUN supports
1/4. Registered only with -DHPHI_ENABLE_SLOW_RESTART_TEST=ON.
"""
import os
from pathlib import Path
import shutil
import sys
import tempfile

import numpy as np
import restart_common as rc
from spectrum_bicg_restart import basis, hamiltonian, checkpoint


def run(root):
    print('Building independent 4900-state Hubbard ED reference', flush=True)
    states = basis(4, 4, sites=8)
    energies, vectors = np.linalg.eigh(hamiltonian(states, sites=8))
    assert energies[1]-energies[0] > 0.1
    rhs = vectors[:, 0]*np.array([s & 1 for s in states])
    weights = abs(vectors.T @ rhs)**2
    np.testing.assert_allclose(weights.sum(), .5, atol=1e-12)
    omega = -2+np.arange(21)*(16/21)+.03j
    expected = np.sum(weights/(omega[:, None]+energies[0]-energies), axis=1)
    energy = energies[0]
    np.savez(root/'ed_reference.npz', omega=omega, expected=expected, energy=energy)
    del vectors
    base = root/'base'
    rc.generate(base, 'L=8\nmodel=Hubbard\nlattice=chain\nmethod=CG\nt=1\nU=4\n'
                'nelec=8\n2Sz=0\nexct=1\nEigenVecIO=out\nLanczosEps=24\n')
    rc.run(base, 'ground')
    (base/'pair.def').write_text('=====\nNPair 1\n=====\n=====\n=====\n0 0 0 0 1 1 0\n')
    (base/'spec.def').write_text(
        'ModPara modpara.def\nLocSpin locspn.def\nTrans trans.def\n'
        'CoulombIntra coulombintra.def\nCalcMod calcmod.def\n'
        'SpectrumVec zvo_eigenvec_0\nPairExcitation pair.def\n')
    for key, value in [('OmegaOrg', f'{energy:.17g} 0'), ('OmegaMin', '-2 .03'),
                       ('OmegaMax', '14 .03'), ('NOmega', 21), ('LanczosEps', 10)]:
        rc.set_key(base, 'modpara.def', key, value)

    def solve(folder, mode, steps, label, fail=None):
        rc.set_key(folder, 'calcmod.def', 'CalcSpec', mode)
        rc.set_key(folder, 'modpara.def', 'Lanczos_max', steps)
        result = folder/'output/zvo_DynamicalGreen.dat'
        result.unlink(missing_ok=True)
        rc.run(folder, label, namelist='spec.def', fail=fail, timeout=300)
        if fail:
            assert not result.exists()
            return
        rows = np.loadtxt(result, ndmin=2)
        assert rows.shape == (21, 4) and np.isfinite(rows).all()
        np.testing.assert_allclose(rows[:, 0]+1j*rows[:, 1], omega, atol=1e-10, rtol=0)
        values = rows[:, 2]+1j*rows[:, 3]
        print(f'{label}: max error against ED = {max(abs(values-expected)):.12e}', flush=True)
        np.testing.assert_allclose(values, expected, atol=2e-9, rtol=0)
        return values

    direct = solve(base, 1, 6000, 'direct')
    saved = root/'saved'
    shutil.copytree(base, saved)
    solve(saved, 3, 150, 'interrupt', fail='BiCG spectrum did not finish successfully')
    assert int((saved/'output/zvo_TMComponents.dat').read_text().split()[0]) == 150
    state = checkpoint(saved)
    for mode in (4, 5):
        resumed = root/f'resume-{mode}'
        shutil.copytree(saved, resumed)
        actual = solve(resumed, mode, 6000, f'3-to-{mode}')
        np.testing.assert_allclose(actual, direct, atol=2e-9, rtol=0)
        if mode == 4:
            assert checkpoint(resumed) == state
    replay = solve(base, 2, 6000, 'coefficient-replay')
    np.testing.assert_allclose(replay, direct, atol=2e-9, rtol=0)
    print('PASS: 150-step continuation agrees with independent ED', flush=True)


if __name__ == '__main__':
    if rc.mpi_size() not in (1, 4):
        print('SKIP: this Hubbard regression supports 1 or 4 ranks')
        sys.exit(77)
    keep = os.environ.get('HPHI_RESTART_TEST_DIR')
    if keep:
        root = Path(keep).resolve()
        root.mkdir(parents=True, exist_ok=False)
        run(root)
    else:
        with tempfile.TemporaryDirectory(prefix='bicg-restart-long-', dir=Path.cwd()) as temp:
            run(Path(temp))
