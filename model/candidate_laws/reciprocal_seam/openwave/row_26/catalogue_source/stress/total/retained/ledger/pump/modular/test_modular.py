"""Read actual bins. Work with log tails even when the blank underflows."""

import json
import numpy as np
from scipy.special import log_ndtr
from . import read as r


def test_replay():
    assert r.run() == json.loads((r.HERE / "readings.json").read_text())


def distribution(mu):
    edges = np.arange(-32768, 32769) * float(r.STEP) - mu
    edges[0], edges[-1] = -np.inf, np.inf
    # Reflect positive tail cells before differencing cumulative weights.
    left, right = edges[:-1], edges[1:]
    a = log_ndtr(np.where(left > 0, -right, left))
    b = log_ndtr(np.where(left > 0, -left, right))
    out = b + np.log(-np.expm1(a - b))
    assert np.isfinite(out).all() and abs(np.exp(out).sum() - 1) < 1e-13
    return out


def test_counts_and_control():
    # E,B recurrence independent of the P,Y expressions.
    states = np.array([[m / 3 + n, -2 * m] for m, n, _ in r.pump.MIX], float)
    weights = np.array([float(w) for _, _, w in r.pump.MIX])
    log_blank = distribution(0)
    blank = np.exp(log_blank)
    price = 722 / np.sqrt(5)
    raw = []
    for wait in range(12):
        z = states[:, 0] * 12 / np.sqrt(648 / np.sqrt(5))
        if wait in (0, 1, 5, 11):
            for copies in (1, 512):
                active = np.zeros_like(blank)
                for w, m in zip(weights, z / np.sqrt(copies), strict=True):
                    positive = np.exp(distribution(m))
                    active += w * (positive + positive[::-1]) / 2
                tangent = active - blank
                at_blank = -tangent @ log_blank
                assert abs(at_blank - price / copies) < 0.0001
                prob = float(r.PROB)
                with np.errstate(divide="ignore"):
                    log_prob = np.logaddexp(
                        log_blank + np.log1p(-prob), np.log(active * prob)
                    )
                interior = -tangent @ log_prob
                if copies == 512:
                    assert abs(interior - price / 512) < 0.0055
                else:
                    assert 0 < interior < 9
        raw.append(z[1] ** 2 / 2)
        states[:, 1] -= 2 * states[:, 0]
        states[:, 0] += states[:, 1] / 3
    # One fixed drive gives the same work yet its first electric score is zero.
    assert raw[0] == 0 and raw[1] > price


def test_nested_contacts():
    p, C, A = r.pump.chart()
    d = np.array(C[:, 0] - C[:, 1], float).ravel()
    K = np.array(C * A.inv() * C.T, float)
    lam, U = np.linalg.eigh(K)
    G = (U * (9 * np.sqrt(np.where(lam > 1e-10, lam, 0) / (1 - lam / 36)))) @ U.T
    scale = []
    for group in [
        np.flatnonzero(d),
        np.arange(16),
        np.arange(len(d)),
        np.flatnonzero(d == 0),
        np.array([0]),
    ]:
        M = G[np.ix_(group, group)]
        direction = d[group]
        scale.append(direction @ np.linalg.pinv(M, hermitian=True) @ direction)
    np.testing.assert_allclose(scale[:3], np.full(3, 12 * np.sqrt(5) / 54), rtol=1e-10)
    assert scale[3] == 0 and 0 < scale[4] < scale[0]
