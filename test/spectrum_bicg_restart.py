"""BiCG continuation: interrupted 3 -> 4/5 versus direct solve and independent ED.

Run with python3 spectrum_bicg_restart.py /path/to/HPhi. MPIRUN selects 1 or
4 ranks (Hubbard site decomposition). Expert inputs are generated serially.
HPHI_RESTART_TEST_DIR retains inputs/logs for diagnosis; otherwise use a temp dir.
"""
import os
from pathlib import Path
import shutil
import sys
import tempfile

import numpy as np
import restart_common as rc


def basis(up, down, sites=4):
    return [s for s in range(1 << (2*sites))
            if sum((s >> (2*i)) & 1 for i in range(sites)) == up
            and sum((s >> (2*i+1)) & 1 for i in range(sites)) == down]


def fermion(s, orbital, create):
    if bool(s & (1 << orbital)) == create:
        return None
    return s ^ (1 << orbital), (-1)**((s & ((1 << orbital)-1)).bit_count())


def hamiltonian(states, sites=4):
    """Periodic Hubbard, t=1, U=4; no HPhi matrix/coefficients used."""
    lookup = {s: i for i, s in enumerate(states)}
    h = np.zeros((len(states), len(states)))
    for col, s in enumerate(states):
        h[col, col] = 4*sum(((s >> (2*i)) & 3) == 3 for i in range(sites))
        for i in range(sites):
            j = (i+1) % sites
            for spin in (0, 1):
                for a, b in ((2*i+spin, 2*j+spin), (2*j+spin, 2*i+spin)):
                    r = fermion(s, b, False)
                    if r is not None:
                        q = fermion(r[0], a, True)
                        if q is not None:
                            h[lookup[q[0]], col] -= r[1]*q[1]
    np.testing.assert_allclose(h, h.T, atol=0, rtol=0)
    return h


def exact():
    source, target = basis(2, 2), basis(1, 2)
    e, u = np.linalg.eigh(hamiltonian(source))
    assert e[1]-e[0] > 0.1, "ground state must be nondegenerate"
    rhs = np.zeros(len(target))
    lookup = {s: i for i, s in enumerate(target)}
    for s, value in zip(source, u[:, 0]):
        r = fermion(s, 0, False)
        if r is not None:
            rhs[lookup[r[0]]] += r[1]*value
    poles, vectors = np.linalg.eigh(hamiltonian(target))
    weights = abs(vectors.T @ rhs)**2
    np.testing.assert_allclose(weights.sum(), 0.5, atol=1e-12)
    grid = -8 + np.arange(41)*0.4 + 0.3j
    return grid, np.sum(weights/(grid[:, None] + e[0]-poles), axis=1), e[0]


def prepare(folder, energy):
    rc.generate(folder, 'L=4\nmodel=Hubbard\nlattice=chain\nmethod=CG\nt=1\nU=4\n'
                'nelec=4\n2Sz=0\nexct=1\nEigenVecIO=out\nLanczosEps=24\n')
    rc.run(folder, 'ground')
    (folder/'single.def').write_text('=====\nNSingle 1\n=====\n=====\n=====\n0 0 0 1 0\n')
    (folder/'spec.def').write_text(
        'ModPara modpara.def\nLocSpin locspn.def\nTrans trans.def\n'
        'CoulombIntra coulombintra.def\nCalcMod calcmod.def\n'
        'SpectrumVec zvo_eigenvec_0\nSingleExcitation single.def\n')
    for key, value in [('OmegaOrg', f'{energy:.17g} 0'), ('OmegaMin', '-8 0.3'),
                       ('OmegaMax', '8.4 0.3'), ('NOmega', 41)]:
        rc.set_key(folder, 'modpara.def', key, value)


def solve(folder, mode, steps, label, fail=None):
    rc.set_key(folder, 'calcmod.def', 'CalcSpec', mode)
    rc.set_key(folder, 'modpara.def', 'Lanczos_max', steps)
    result = folder/'output/zvo_DynamicalGreen.dat'
    result.unlink(missing_ok=True)
    log = rc.run(folder, label, namelist='spec.def', fail=fail, timeout=60)
    if fail:
        assert not result.exists(), 'a failed solve published a spectrum'
        return log
    rows = np.loadtxt(result, ndmin=2)
    assert rows.shape == (41, 4) and np.isfinite(rows).all()
    np.testing.assert_allclose(rows[:, 0], -8+np.arange(41)*0.4, atol=1e-10)
    return rows[:, 2] + 1j*rows[:, 3]


def checkpoint(folder):
    return {p.name: p.read_bytes() for p in (folder/'output').glob('zvo_*')
            if 'TMComponents' in p.name or 'recalcvec' in p.name}


def main(root):
    grid, expected, energy = exact()
    base = root/'base'
    prepare(base, energy)
    direct = solve(base, 1, 200, 'direct')
    np.testing.assert_allclose(direct, expected, atol=2e-9, rtol=0)
    print('direct vs ED max error:', max(abs(direct-expected)), flush=True)
    # Mode 2 must still work without any eigenvector or residual-vector files.
    replay = root/'replay'
    shutil.copytree(base, replay)
    for p in (replay/'output').glob('*eigenvec*'):
        p.unlink()
    np.testing.assert_allclose(solve(replay, 2, 200, 'replay'), expected, atol=2e-9, rtol=0)
    (replay/'output/zvo_TMComponents.dat').unlink()
    solve(replay, 2, 200, 'missing-coefficients', fail='BiCG restart coefficients are missing')
    for cut in (1, 2):
        saved = root/f'saved-{cut}'
        shutil.copytree(base, saved)
        solve(saved, 3, cut, 'interrupt', fail='BiCG spectrum did not finish successfully')
        state = checkpoint(saved)
        assert len(state) == rc.mpi_size()+1
        assert int((saved/'output/zvo_TMComponents.dat').read_text().split()[0]) == cut
        for mode in (4, 5):
            resumed = root/f'resume-{cut}-{mode}'
            shutil.copytree(saved, resumed)
            value = solve(resumed, mode, 200, 'resume')
            error = max(abs(value-expected))
            print(f'3->{mode}, cut={cut}, ED error={error:.3e}', flush=True)
            np.testing.assert_allclose(value, expected, atol=2e-9, rtol=0)
            np.testing.assert_allclose(value, direct, atol=2e-9, rtol=0)
            if mode == 4:
                assert checkpoint(resumed) == state, 'CalcSpec 4 changed its input checkpoint'
                again = solve(resumed, 4, 200, 'repeat')
                np.testing.assert_allclose(again, expected, atol=2e-9, rtol=0)
            else:
                assert int((resumed/'output/zvo_TMComponents.dat').read_text().split()[0]) > cut
                # A second interrupted generation checks that mode 5 writes a
                # coherent coefficient/vector pair for subsequent continuation.
                chained = root/f'chained-{cut}'
                shutil.copytree(saved, chained)
                solve(chained, 5, 1, 'interrupt-again',
                      fail='BiCG spectrum did not finish successfully')
                again = solve(chained, 4, 200, 'read-mode5-checkpoint')
                np.testing.assert_allclose(again, expected, atol=2e-9, rtol=0)
    # Both files absent: keep the historical scratch behavior for 4/5.
    for mode in (4, 5):
        fresh = root/f'fresh-{mode}'
        shutil.copytree(base, fresh)
        (fresh/'output/zvo_TMComponents.dat').unlink()
        np.testing.assert_allclose(solve(fresh, mode, 200, 'fresh'), expected, atol=2e-9, rtol=0)
    for mode in (4, 5):
        for damage in ('coefficients', 'all-vectors', 'one-vector', 'truncated', 'steps'):
            broken = root/f'broken-{mode}-{damage}'
            shutil.copytree(root/'saved-2', broken)
            vectors = sorted((broken/'output').glob('*recalcvec*'))
            if damage == 'coefficients':
                (broken/'output/zvo_TMComponents.dat').unlink()
            elif damage == 'all-vectors':
                for p in vectors:
                    p.unlink()
            elif damage == 'one-vector':
                vectors[-1].unlink()
            elif damage == 'truncated':
                vectors[-1].write_bytes(vectors[-1].read_bytes()[:-16])
            else:
                import struct
                data = vectors[-1].read_bytes()
                vectors[-1].write_bytes(struct.pack('=i', 1)+data[4:])
            solve(broken, mode, 200, 'reject', fail='BiCG restart')
    print('PASS: continuation, replay, repeated reads, missing/corrupt checkpoints', flush=True)


if __name__ == '__main__':
    if rc.mpi_size() not in (1, 4):
        print('SKIP: this small Hubbard regression supports 1 or 4 ranks')
        sys.exit(77)
    keep = os.environ.get('HPHI_RESTART_TEST_DIR')
    if keep:
        root = Path(keep).resolve()
        root.mkdir(parents=True, exist_ok=False)
        main(root)
    else:
        with tempfile.TemporaryDirectory(prefix='bicg-restart-', dir=Path.cwd()) as temp:
            main(Path(temp))
