"""Independent raw-column path calculation for the Counter position likelihood."""
from types import SimpleNamespace

import numpy as np
import pytest

from . import counter, positions, read


def sample():
    c = SimpleNamespace(area=np.array([1.3, .9, 1.1]),
                        edges=np.array([[0, 1], [1, 2], [0, 2]]),
                        weight=np.array([.8, 1.2, .7]), radius=2.)
    rng = np.random.default_rng(1709)
    r = np.array([[3., 1., -2.6], [3., 2.9, -.2], [-.3, -3., .4], [.1, .6, 1.]])
    return c, r, rng.normal(size=r.shape), rng.normal(size=(4, 2, 6))


def dense(c, r, drive, d, pos, start, diagonal, omit):
    # At each reached history the adaptive joint density equals that of the
    # causal factors frozen at this path. Build an affine map of all noises.
    n, q = r.shape
    h = s = 1/3
    C = np.eye(q)[c.edges[:, 0]] - np.eye(q)[c.edges[:, 1]]
    G = np.sqrt(c.weight[:, None] / c.area) * C
    B = np.vstack((G, np.sqrt(1.5)/(2*c.radius) * np.eye(q)))
    m = len(B)
    width = 4*m + 2*q
    unit = np.eye(2*q+n*width+1)
    x = np.sqrt(1.5) * unit[:q]
    p = np.sqrt(1.5) * unit[q:2*q]
    rows, outcomes, ends = [], [], []
    for t, row in enumerate(d):
        idx = 2*q + width*t
        opening, left, meter, drift, closing, right = np.split(
            unit[idx:idx+width], np.cumsum([m, m, q, q, m]))
        K = B.T @ np.diag(np.r_[row[c.edges].mean(axis=1), row]) @ B
        if not omit:
            K += np.diag((C.T @ (c.weight * (C @ row))) / (4*c.area))
        if diagonal:
            K = K * np.eye(q)
        if t >= start:
            rows.append(B @ x + opening / np.sqrt(s))
            outcomes.append(pos[t, 0])
        p += -h/2 * K @ x + np.sqrt(s/4) * B.T @ left
        p[:, -1] += drive[t]
        rows.append(p + meter / np.sqrt(2*s))
        outcomes.append(r[t])
        x += h * row[:, None] * p + np.sqrt(s/2) * drift
        if t >= start:
            rows.append(B @ x + closing / np.sqrt(s))
            outcomes.append(pos[t, 1])
        p += -h/2 * K @ x + np.sqrt(s/4) * B.T @ right
        ends.append(sum(map(len, outcomes)))
    affine = np.vstack(rows)
    noise, mean = affine[:, :-1], affine[:, -1]
    root = np.linalg.cholesky(noise @ noise.T)
    z = np.linalg.solve(root, np.concatenate(outcomes)-mean)
    logp = -.5 * (z**2 + np.log(2 * np.pi)) - np.log(root.diagonal())
    return np.array([v.sum() for v in np.split(logp, ends[:-1])])


@pytest.mark.parametrize("name", positions.NAMES)
def test_joint_and_marginal(name):
    c, r, drive, pos = sample()
    d = counter.replay(c, r)
    assert np.any(d[1:] != d[:-1])
    if name == "common":
        d = np.broadcast_to(np.average(d, weights=c.area, axis=1)[:, None], d.shape)
    if name == "dipole":
        # Test a projected path on three sites. Full spherical projection
        # itself is exercised by the comparison with saved dipole scores.
        d = d @ np.array([[1., 0., .5], [0., 1., .5], [0., 0., 0.]])
    opts = dict(diagonal=name == "diagonal", omit=name == "omitted")
    for start in (0, len(r)//2, len(r)):
        actual = positions.increments(c, r, drive, d, pos, start=start, **opts)
        expected = dense(c, r, drive, d, pos, start, **opts)
        np.testing.assert_allclose(actual, expected, atol=2e-12, rtol=0)
        if start == len(r) and name != "diagonal":
            baseline = read.likelihood(r, drive, *read.matrices(c), d, c.edges,
                                       action=True, curvature=not opts["omit"])
            np.testing.assert_allclose(actual, baseline[:, 0], atol=2e-12, rtol=0)


def test_unused_positions_cannot_change_the_score():
    c, r, drive, y = sample()
    d = counter.replay(c, r)
    baseline = positions.increments(c, r, drive, d, y, start=2)
    y[:2] += 100.
    np.testing.assert_array_equal(baseline, positions.increments(c, r, drive, d, y, start=2))
    y[2:] += 100.
    assert positions.increments(c, r, drive, d, y, start=2).sum() < baseline.sum()-100.
