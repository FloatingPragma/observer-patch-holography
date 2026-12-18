"""Checks on the archived Weave response. No additional hand readings."""
import json

import numpy as np
import pytest
from scipy.linalg import expm

from ..chime import ports, sphere
from . import hands, law, response


@pytest.fixture(scope='module')
def held():
    book = json.loads((law.HERE/'manifest.json').read_bytes())
    return {key: response.trial(key, book) for key in book if key.startswith('L2-')}


def test_endpoint_jacobians():
    info, tape, signs, _ = response.read.receive(law.HERE/'records/L2-7303')
    eligible = [s for s in hands.paths(info, tape, signs) if s.age >= 5]
    examples = [eligible[0], eligible[10], max(eligible, key=lambda s: s.age)]
    x, y, smallest = response.transfer(examples)
    prob, jac, _ = response.response(x, y)
    step = 1.e-5

    def product(pulses):
        result = np.eye(5)
        for p, z in pulses:
            result = expm(1j*z*ports.H[p]) @ result
        return result

    for i, path in enumerate(examples):
        labels, angles = zip(*path.angles[:12])
        prefix = product(path.angles[:12])
        suffix = product(path.angles[12:])
        phase = np.diag([1., 1., 1.] + [np.exp(-1j*path.age*np.pi/6)]*2)
        ket = prefix @ law.PLUS
        bra = law.TEST[path.end % 2].conj() @ phase @ suffix
        np.testing.assert_allclose(ket, x[i], atol=1.e-12, rtol=0)
        np.testing.assert_allclose(bra, y[i].conj(), atol=1.e-12, rtol=0)
        np.testing.assert_allclose(abs(bra @ ket)**2, prob[i], atol=1.e-12, rtol=0)

        # Ambient real derivatives of the full prefix rather than Lie coordinates.
        def shifted(d):
            return product(zip(labels, np.array(angles)+d))

        diff = np.stack([(shifted(d)-shifted(-d))/(2*step) for d in step*np.eye(12)])
        columns = diff.reshape(12, 25)
        sv = np.linalg.svd(np.column_stack([columns.real, columns.imag]), compute_uv=False)
        np.testing.assert_allclose(sv[-1], smallest[i], atol=2.e-10, rtol=0)
        assert sv[-1] > 1.e-9

        def perturbed(h, t):
            return abs(bra @ expm(1j*t*h) @ ket)**2

        slope = [(perturbed(h, step)-perturbed(h, -step))/(2*step) for h in ports.H]
        np.testing.assert_allclose(slope, jac[i], atol=2.e-10, rtol=0)


def test_held_twirl_losses_and_ranks(held):
    saved = json.loads((law.HERE/'response.json').read_bytes())['L2']
    table = {k: np.concatenate([t[k] for t in held.values()]) for k in next(iter(held.values()))}
    x, y, last = (table[k] for k in ('x', 'y', 'last'))
    analyzer = law.TEST[table['parity']]

    def shifted(before, after, t):
        columns = []
        for h in ports.H:
            value = (expm(1j*t*h) @ before.T).T
            columns.append(abs((after.conj()*value).sum(axis=1))**2)
        return np.column_stack(columns)

    # Discrete average cancels all nonzero frequencies in {-2,-1,0,1,2}.
    original = abs((last*analyzer.conj()).sum(axis=1))**2
    mixed = sum(shifted(x, y, k*2*np.pi/3) for k in range(3))/3
    np.testing.assert_allclose(original, table['p'], atol=2.e-11, rtol=0)
    np.testing.assert_allclose(mixed, table['mix'], atol=2.e-12, rtol=0)
    step = 1.e-5
    delta = (shifted(x, y, step)-shifted(x, y, -step))/(2*step)
    terminal = (shifted(last, analyzer, step)-shifted(last, analyzer, -step))/(2*step)
    np.testing.assert_allclose(delta, table['J'], rtol=0, atol=2.e-10)

    for label, mask in [('all', table['age'] >= 5), ('separate', table['separate'])]:
        found = response.summarize(table, mask)
        obs, p, q = table['obs'][mask], original[mask], mixed[mask]
        actual = np.log(p[obs]).sum()+np.log1p(-p[~obs]).sum()
        loss = actual-np.log(q[obs]).sum(axis=0)-np.log1p(-q[~obs]).sum(axis=0)
        f = delta[mask]/np.sqrt(p*(1-p))[:, None]
        sv = np.linalg.svd(f, compute_uv=False)
        for row in (saved[label], found):
            assert row['n'] == len(obs)
            np.testing.assert_allclose(row['twirl_loss'], loss, atol=1.e-8, rtol=0)
            np.testing.assert_allclose(row['singular_values'], sv, atol=1.e-7, rtol=0)
            assert row['rank'] == np.linalg.matrix_rank(f, tol=1.e-7) == 12
            assert row['terminal_rank'] == np.linalg.matrix_rank(terminal[mask], tol=1.e-7) == 7


def test_separate_by_actual_contact_identity(held):
    # Ignore angle magnitudes. Follow a list of (write, unordered pair) IDs per hand.
    for key, data in held.items():
        folder = law.HERE/'records'/key
        log = json.loads((folder/'home.json').read_bytes())
        n, steps = len(log['faces']), log['passes']
        with np.load(folder/'versions.npz', allow_pickle=False) as archive:
            signs = archive['hand'][:steps]
        contacts = []
        for i, row in enumerate(log['partners']):
            for pos, j in enumerate(row):
                if i < j:
                    contacts.append((i, j, pos))
        priority = log['ballots']
        contacts.sort(key=lambda pair: sorted((priority[pair[0]], priority[pair[1]]),
                                              reverse=True), reverse=True)
        codes = sphere._codes(log).reshape(n, steps, 3)
        paths = [[] for _ in range(n)]
        ages = [0]*n
        trials, outcomes, durations = [], [], []
        for t, signs_at_t in enumerate(signs):
            ages = [a+1 for a in ages]
            for k, (i, j, slot) in enumerate(contacts):
                tag = t*len(contacts)+k
                paths[i].append(tag)
                paths[j].append(tag)
                code = int(codes[i, t, slot])
                if abs(code//27-code//9 % 3) == 1 and code//27 != code//3 % 3:
                    paths[i], paths[j] = paths[j], paths[i]
                    ages[i], ages[j] = ages[j], ages[i]
            for i in np.flatnonzero(signs_at_t):
                if ages[i] >= 5:
                    trials.append(paths[i])
                    outcomes.append(signs_at_t[i] > 0)
                    durations.append(ages[i])
                paths[i], ages[i] = [], 0
        np.testing.assert_array_equal(outcomes, data['obs'])
        np.testing.assert_array_equal(durations, data['age'])
        used = set()
        for i in sorted(range(len(trials)), key=lambda j: len(trials[j])):
            assert len(set(trials[i])) == len(trials[i])
            assert used.isdisjoint(trials[i]) == data['separate'][i]
            if data['separate'][i]:
                used.update(trials[i])
