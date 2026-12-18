"""Direct checks of return currents, including the Gaussian mixture bound."""
from itertools import product

import numpy as np
from scipy.linalg import block_diag

from . import ring_impulse as ri, ring_memory as ring


def test_coupled_errors_and_all_reset_bits():
    arms = [np.array([[.4, .1], [-.4, -.1]]), np.zeros((0, 2)),
            np.array([[.2, .5], [.3, -.4], [-.5, -.1]])]
    v = np.array([3., 1.5, 1.5, 3.])
    s = np.array([1., 2.])
    r = np.array([[.8, .2], [-.1, 1.1], [.2, -.3]])
    z, N = ri.scores(r, v, arms, s)
    A = block_diag(*(a.T for a in arms))
    R = np.kron(np.diff(np.eye(4), axis=0), np.eye(2))
    covariance = (R*v.repeat(2)) @ R.T + np.diag(np.tile(s*s*13/75, 3))
    L = np.linalg.cholesky(covariance)
    W = np.linalg.solve(L, A)
    np.testing.assert_allclose(z, W.T @ np.linalg.solve(L, r.ravel()), atol=1e-13)
    np.testing.assert_allclose(N, W.T @ W, atol=1e-13)
    # Integrate the Gaussian in the observation space before averaging
    # the exact discrete reset law. No off-diagonal comparison here.
    trials = ri.TRIALS
    rate = .25
    bits = np.array(list(product([-1, 1], repeat=5))).T
    G = np.eye(6)+2*rate*W @ W.T
    shifted = np.linalg.solve(np.linalg.cholesky(G), W @ bits)
    ev = np.linalg.eigvalsh(G)
    score = ri.gain(z, N, trials, rate)
    for lower, impulse in zip(score, trials, strict=True):
        mgf = np.mean(np.exp(-rate*impulse**2*(shifted**2).sum(0)))/np.sqrt(ev.prod())
        exact = -rate*(z @ z)-np.log(mgf)
        assert lower <= exact+1.e-12
        if impulse == 0:
            np.testing.assert_allclose(lower, exact, atol=1.e-12)
    assert score[0] < score[-1]


def test_both_electric_copies_and_masks():
    data = ri.reports('L1-7092')
    alt = ri.reports('L1-7092', reverse=True)
    for x, y in zip(data[3], alt[3], strict=True):
        np.testing.assert_allclose(x, y, atol=1.e-12)
        np.testing.assert_allclose(x.sum(axis=0), 0., atol=1.e-12)
    opening, closing, correction, arms, s = data
    cap = max(map(len, arms))
    chunks = list(ri.blocks(*data, cap=cap))
    assert len(chunks) > 1
    assert sum(sum(map(len, row[2])) for row in chunks) == sum(map(len, arms))
    times = {id(a): i for i, a in enumerate(arms)}
    for x, v, acts, _ in chunks:
        start, end = times[id(acts[0])], times[id(acts[-1])]
        before = opening[start] if start else 0.
        expected = closing[end]-before+correction[start:end+1].sum(axis=0)
        np.testing.assert_allclose(x.sum(axis=0), expected, atol=1.e-12)
        np.testing.assert_array_equal(v[1:-1], 1.5)
        assert v[0] == (3. if start else 0.) and v[-1] == 3.


def test_full_circulation_and_local_control():
    summary = ri.run()
    assert summary['all']['hands'] == 8984
    for name in ['all', 'shorter']:
        data = summary[name]
        assert data['gain'][0] < np.log(2000)
        assert min(data['gain'][-2:]) > np.log(2000)
    parts = [ring.readings('L2-7093')]
    rates = ring.compare(parts, .5253441048502933, False)['lower_gain']
    assert min(min(g.values()) for g in rates.values()) > np.log(2000)
