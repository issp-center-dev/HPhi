"""BiCG continuation: 3 -> 4/5 (interrupted or converged) versus direct solve and independent ED.

Run with python3 spectrum_bicg_restart.py /path/to/HPhi. MPIRUN selects 1 or
4 ranks (Hubbard site decomposition). Expert inputs are generated serially.
HPHI_RESTART_TEST_DIR retains inputs/logs for diagnosis; otherwise use a temp dir.

Two models are used. The four-site chain converges in about ten iterations
and covers the file handling (which files are read and written, rejected
checkpoints). In exact arithmetic the projection <A phi|r_k> vanishes for
k >= 1, so that a continuation which loses the bra A|phi> still gives the
right numbers there. The six-site chain (about 150 iterations, interrupted
after 50) is long enough for the biorthogonality to be lost in floating
point: there a continuation without the bra is wrong by about 2e-3, and
the comparison with exact diagonalization detects it.
"""
import os
from pathlib import Path
import shutil
import stat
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

    def krylov(steps):
        """Galerkin approximation in span{b, Hb, ..., H^(steps-1) b}: what
        `steps` BiCG iterations give before convergence (H real symmetric,
        shadow residual equal to the residual)."""
        h = hamiltonian(target)
        columns = [rhs]
        for _ in range(steps-1):
            columns.append(h @ columns[-1])
        q, _ = np.linalg.qr(np.array(columns).T)
        b, t = q.T @ rhs, q.T @ h @ q
        return np.array([b @ np.linalg.solve((z+e[0])*np.eye(steps)-t, b) for z in grid])

    return grid, np.sum(weights/(grid[:, None] + e[0]-poles), axis=1), e[0], krylov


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
    return {p.name: 'directory' if p.is_dir() else p.read_bytes()
            for p in (folder/'output').glob('zvo_*')
            if ('TMComponents' in p.name or 'recalcvec' in p.name)
            and not p.name.endswith('.tmp')}


def saved_steps(folder):
    return int((folder/'output/zvo_TMComponents.dat').read_text().split()[0])


def leftovers(folder):
    """Temporary files of an interrupted save (none may remain after a run)."""
    return sorted(p.name for p in (folder/'output').glob('*.tmp') if not p.is_dir())


def assert_converged_restart(folder, label):
    """The run found a converged checkpoint and did no iteration."""
    text = (folder/f'{label}.log').read_text()
    assert 'are already converged' in text, text
    assert 'Iteration     Status' not in text, f'{label} iterated on a converged checkpoint:\n{text}'


def six_sites(root):
    """Continuation after the loss of biorthogonality, against 400-state ED.

    n_up(0) on the half-filled six-site chain, eta = 0.03, about 150
    iterations. Without the bra A|phi> in the continued run, 3 -> 4 is
    wrong by about 2e-3 here (4e-4 to 2e-3 for an interruption after 40 to
    60 iterations), although the run ends normally.
    """
    sites, cut = 6, 50
    states = basis(3, 3, sites)
    energies, vectors = np.linalg.eigh(hamiltonian(states, sites))
    assert energies[1]-energies[0] > 0.1, "ground state must be nondegenerate"
    rhs = vectors[:, 0]*np.array([s & 1 for s in states])
    weights = abs(vectors.T @ rhs)**2
    np.testing.assert_allclose(weights.sum(), .5, atol=1e-12)
    omega = -2+np.arange(21)*(16/21)+.03j
    expected = np.sum(weights/(omega[:, None]+energies[0]-energies), axis=1)
    base = root/'six'
    rc.generate(base, 'L=6\nmodel=Hubbard\nlattice=chain\nmethod=CG\nt=1\nU=4\n'
                'nelec=6\n2Sz=0\nexct=1\nEigenVecIO=out\nLanczosEps=24\n')
    rc.run(base, 'ground')
    (base/'pair.def').write_text('=====\nNPair 1\n=====\n=====\n=====\n0 0 0 0 1 1 0\n')
    (base/'spec.def').write_text(
        'ModPara modpara.def\nLocSpin locspn.def\nTrans trans.def\n'
        'CoulombIntra coulombintra.def\nCalcMod calcmod.def\n'
        'SpectrumVec zvo_eigenvec_0\nPairExcitation pair.def\n')
    for key, value in [('OmegaOrg', f'{energies[0]:.17g} 0'), ('OmegaMin', '-2 .03'),
                       ('OmegaMax', '14 .03'), ('NOmega', 21), ('LanczosEps', 10)]:
        rc.set_key(base, 'modpara.def', key, value)

    def solve(folder, mode, steps, label, fail=None):
        rc.set_key(folder, 'calcmod.def', 'CalcSpec', mode)
        rc.set_key(folder, 'modpara.def', 'Lanczos_max', steps)
        result = folder/'output/zvo_DynamicalGreen.dat'
        result.unlink(missing_ok=True)
        rc.run(folder, label, namelist='spec.def', fail=fail, timeout=120)
        if fail:
            assert not result.exists(), 'a failed solve published a spectrum'
            return None
        rows = np.loadtxt(result, ndmin=2)
        assert rows.shape == (21, 4) and np.isfinite(rows).all()
        np.testing.assert_allclose(rows[:, 0]+1j*rows[:, 1], omega, atol=1e-10, rtol=0)
        values = rows[:, 2]+1j*rows[:, 3]
        print(f'six sites, {label}: ED error={max(abs(values-expected)):.3e}', flush=True)
        np.testing.assert_allclose(values, expected, atol=2e-9, rtol=0,
                                   err_msg=f'six sites, {label}')
        return values

    def copy(source, name):
        shutil.copytree(source, root/name)
        return root/name

    solve(base, 1, 6000, 'direct')
    total = saved_steps(base)
    assert total > 2*cut, f'the direct solve converged in {total} steps: too short for this test'
    saved = copy(base, 'six-saved')
    solve(saved, 3, cut, 'interrupt', fail='BiCG spectrum did not finish successfully')
    assert saved_steps(saved) == cut
    state = checkpoint(saved)
    assert len(state) == rc.mpi_size()+1
    # The comparison that detects a continuation without the bra A|phi>.
    resumed = copy(saved, 'six-4')
    solve(resumed, 4, 6000, '3->4')
    assert checkpoint(resumed) == state, 'CalcSpec 4 changed its input checkpoint'
    # 3 -> 5 to convergence, then replay of the coefficients written by 5.
    resumed = copy(saved, 'six-5')
    solve(resumed, 5, 6000, '3->5')
    assert saved_steps(resumed) > cut
    # A converged checkpoint (written by 5) read again: no further iteration,
    # the spectrum of the saved state, files untouched.
    state5 = checkpoint(resumed)
    for mode in (4, 5):
        solve(resumed, mode, 6000, f'3->5->{mode} converged')
        assert_converged_restart(resumed, f'3->5->{mode} converged')
        assert checkpoint(resumed) == state5, f'CalcSpec {mode} changed a converged checkpoint'
    # "Converged" is judged by the run that reads the data, for its own
    # frequencies and threshold: with a smaller broadening and a threshold
    # 100 times smaller the same checkpoint is not converged, and CalcSpec 4
    # iterates on.
    finer = copy(resumed, 'six-54-finer')
    for key, value in [('OmegaMin', '-2 .01'), ('OmegaMax', '14 .01'), ('LanczosEps', 12)]:
        rc.set_key(finer, 'modpara.def', key, value)
    rc.set_key(finer, 'calcmod.def', 'CalcSpec', 4)
    text = rc.run(finer, 'finer', namelist='spec.def', timeout=120)
    assert 'are already converged' not in text and 'Iteration     Status' in text, text
    rows = np.loadtxt(finer/'output/zvo_DynamicalGreen.dat', ndmin=2)
    fine = omega.real+.01j
    values = rows[:, 2]+1j*rows[:, 3]
    reference = np.sum(weights/(fine[:, None]+energies[0]-energies), axis=1)
    print(f'six sites, converged checkpoint read with a smaller broadening and threshold: ED error='
          f'{max(abs(values-reference)):.3e}', flush=True)
    np.testing.assert_allclose(values, reference, atol=2e-9, rtol=0)
    assert checkpoint(finer) == state5, 'CalcSpec 4 changed its input checkpoint'
    for p in (resumed/'output').glob('*eigenvec*'):
        p.unlink()
    solve(resumed, 2, 6000, '3->5->2')
    # 3 -> 5 (interrupted again) -> 5, then replay.
    chained = copy(saved, 'six-55')
    solve(chained, 5, 30, '3->5 interrupted', fail='BiCG spectrum did not finish successfully')
    assert saved_steps(chained) == cut+30
    assert len(checkpoint(chained)) == rc.mpi_size()+1
    solve(chained, 5, 6000, '3->5->5')
    assert saved_steps(chained) > cut+30
    solve(chained, 2, 6000, '3->5->5->2')


def main(root):
    # First, so that a wrong continued spectrum is reported as such.
    six_sites(root)
    grid, expected, energy, krylov = exact()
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
    # Converged checkpoints: 4 and 5 give the saved spectrum without a
    # matrix-vector product and leave the files as they are (one more update
    # on the exhausted Krylov space would divide by zero).
    done = root/'converged-3'
    shutil.copytree(base, done)
    np.testing.assert_allclose(solve(done, 3, 200, 'converged-3'), expected, atol=2e-9, rtol=0)
    state = checkpoint(done)
    assert len(state) == rc.mpi_size()+1
    for mode in (4, 5):
        value = solve(done, mode, 200, f'converged-3-{mode}')
        assert_converged_restart(done, f'converged-3-{mode}')
        print(f'converged 3->{mode}, ED error={max(abs(value-expected)):.3e}', flush=True)
        np.testing.assert_allclose(value, expected, atol=2e-9, rtol=0)
        assert checkpoint(done) == state, f'CalcSpec {mode} changed a converged checkpoint'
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
                # The converged checkpoint written by 5, read by 4 and by 5.
                state5 = checkpoint(resumed)
                for again_mode in (4, 5):
                    label = f'converged-5-{again_mode}'
                    again = solve(resumed, again_mode, 200, label)
                    assert_converged_restart(resumed, label)
                    np.testing.assert_allclose(again, expected, atol=2e-9, rtol=0)
                    assert checkpoint(resumed) == state5, \
                        f'CalcSpec {again_mode} changed a converged checkpoint'
                # A second interrupted generation checks that mode 5 writes a
                # coherent coefficient/vector pair for subsequent continuation.
                chained = root/f'chained-{cut}'
                shutil.copytree(saved, chained)
                solve(chained, 5, 1, 'interrupt-again',
                      fail='BiCG spectrum did not finish successfully')
                assert saved_steps(chained) == cut+1
                # Replay of the coefficients of an interrupted mode 5: the
                # unconverged (cut+1)-step approximation, from ED.
                partial = root/f'chained-replay-{cut}'
                shutil.copytree(chained, partial)
                value = solve(partial, 2, 200, 'replay-interrupted-mode5')
                error = max(abs(value-krylov(cut+1)))
                print(f'3->5->2, {cut+1} steps, Krylov reference error={error:.3e}', flush=True)
                np.testing.assert_allclose(value, krylov(cut+1), atol=2e-9, rtol=0)
                assert max(abs(value-expected)) > 1e-6, 'the interrupted replay is not converged'
                again = solve(chained, 4, 200, 'read-mode5-checkpoint')
                np.testing.assert_allclose(again, expected, atol=2e-9, rtol=0)
    # Both files absent: keep the historical scratch behavior for 4/5.
    for mode in (4, 5):
        fresh = root/f'fresh-{mode}'
        shutil.copytree(base, fresh)
        (fresh/'output/zvo_TMComponents.dat').unlink()
        np.testing.assert_allclose(solve(fresh, mode, 200, 'fresh'), expected, atol=2e-9, rtol=0)
    # A file that exists but cannot be opened is not an absent file: no start
    # from scratch (mode 5 would then overwrite the checkpoint). chmod does
    # not stop root, so those cases need an unprivileged user.
    no_vectors = 'are missing although the coefficients'
    cannot_open = 'cannot be opened'
    damages = {
        'coefficients': 'BiCG restart coefficients are missing',
        'all-vectors': no_vectors,
        'one-vector': no_vectors if rc.mpi_size() == 1 else 'missing on some MPI ranks',
        'truncated': 'header/size is invalid or data are truncated',
        'steps': 'step counts do not match',
        'coefficients-directory': cannot_open,
        'coefficients-directory-no-vectors': cannot_open,
    }
    if os.geteuid() != 0:
        damages.update({'coefficients-unreadable': cannot_open,
                        'coefficients-unreadable-no-vectors': cannot_open,
                        'one-vector-unreadable': cannot_open,
                        'all-vectors-unreadable-no-coefficients': cannot_open})
    else:
        print('SKIP (running as root): unreadable checkpoint files', flush=True)
    for mode in (4, 5):
        for damage, message in damages.items():
            broken = root/f'broken-{mode}-{damage}'
            shutil.copytree(root/'saved-2', broken)
            coefficients = broken/'output/zvo_TMComponents.dat'
            vectors = sorted((broken/'output').glob('*recalcvec*'))
            locked = []
            if damage == 'coefficients' or damage.endswith('no-coefficients'):
                coefficients.unlink()
            if damage == 'all-vectors' or damage.endswith('no-vectors'):
                for p in vectors:
                    p.unlink()
            if damage == 'one-vector':
                vectors[-1].unlink()
            elif damage == 'truncated':
                vectors[-1].write_bytes(vectors[-1].read_bytes()[:-16])
            elif damage == 'steps':
                import struct
                data = vectors[-1].read_bytes()
                vectors[-1].write_bytes(struct.pack('=i', 1)+data[4:])
            elif damage.startswith('coefficients-directory'):
                coefficients.unlink()
                coefficients.mkdir()
            elif damage.startswith('coefficients-unreadable'):
                locked = [coefficients]
            elif damage == 'one-vector-unreadable':
                locked = [vectors[-1]]
            elif damage.startswith('all-vectors-unreadable'):
                locked = vectors
            state = checkpoint(broken)
            for p in locked:
                p.chmod(0)
            try:
                solve(broken, mode, 200, f'reject-{damage}', fail=message)
            finally:
                for p in locked:
                    p.chmod(stat.S_IRUSR | stat.S_IWUSR)
            assert checkpoint(broken) == state, f'CalcSpec {mode} changed a rejected checkpoint ({damage})'
    # A save that fails is an error, and the previous checkpoint survives:
    # the files are written under temporary names and renamed only after
    # every process has closed its file. The failure is injected with a
    # directory in place of a temporary file (works for root as well).
    last = rc.mpi_size()-1
    cannot_save = 'BiCG restart data could not be saved'
    for target in ('zvo_TMComponents.dat', f'zvo_recalcvec_rank_{last}.dat'):
        failed = root/f'save-fails-5-{target}'
        shutil.copytree(root/'saved-2', failed)
        state = checkpoint(failed)
        (failed/'output'/(target+'.tmp')).mkdir()
        solve(failed, 5, 200, 'save-fails', fail=cannot_save)
        assert checkpoint(failed) == state, f'a failed save changed the checkpoint ({target})'
        assert leftovers(failed) == [], leftovers(failed)
        # Without a previous checkpoint (mode 3), and for the coefficients of mode 1.
        for mode in (3, 1):
            if mode == 1 and 'recalcvec' in target:
                continue
            failed = root/f'save-fails-{mode}-{target}'
            shutil.copytree(base, failed)
            for p in (failed/'output').glob('zvo_TMComponents.dat'):
                p.unlink()
            (failed/'output'/(target+'.tmp')).mkdir()
            solve(failed, mode, 200, 'save-fails', fail=cannot_save)
            assert checkpoint(failed) == {}, f'a failed save left files ({mode}, {target})'
            assert leftovers(failed) == [], leftovers(failed)
    # The final name is a directory: the rename fails.
    failed = root/'save-fails-rename'
    shutil.copytree(base, failed)
    (failed/'output/zvo_TMComponents.dat').unlink()
    (failed/f'output/zvo_recalcvec_rank_{last}.dat').mkdir()
    solve(failed, 3, 200, 'save-fails', fail=cannot_save)
    assert leftovers(failed) == [], leftovers(failed)
    # Mode 2 with a coefficient file that cannot be opened.
    if os.geteuid() != 0:
        coefficients = replay/'output/zvo_TMComponents.dat'
        shutil.copy(base/'output/zvo_TMComponents.dat', coefficients)
        coefficients.chmod(0)
        try:
            solve(replay, 2, 200, 'unreadable-coefficients', fail=cannot_open)
        finally:
            coefficients.chmod(stat.S_IRUSR | stat.S_IWUSR)
    print('PASS: continuation, replay, repeated reads, converged checkpoints, failed saves, '
          'missing/unreadable/corrupt checkpoints', flush=True)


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
