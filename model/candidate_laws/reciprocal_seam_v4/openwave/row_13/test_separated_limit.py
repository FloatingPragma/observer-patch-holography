"""Direct neutral comparisons and shifted centre waves on the actual integer sites."""

from itertools import combinations
import json
import numpy as np
from scipy.optimize import brentq

from . import separated_limit as r


def packets(n, size):
    # Build actual neutral rank vectors. The matrix is symmetric for
    # convenience but only the ordered upper triangle counts.
    f = np.zeros(size)
    f[:n] = 2 * np.cos(np.pi * (np.arange(n) + 0.5) / (2 * n + 1)) / np.sqrt(2 * n + 1)
    assert abs(f @ f - 1) < 2e-15
    g = f[::-1]
    if size == 448:
        t = np.sqrt(2) / sum(f)
        return ((f + g) * t + (f - g) * np.sqrt(2 - t * t)) / 2
    ll = np.outer(f, f)
    np.fill_diagonal(ll, 0)
    ll /= np.linalg.norm(ll) / np.sqrt(2)
    rr = ll[::-1, ::-1]
    lr = np.outer(f, g) + np.outer(g, f)

    def wave(u):
        v = (np.sqrt(12) - np.sqrt(2) * u * ll.sum()) / lr.sum()
        w = np.sqrt(1 - u * u - v * v)
        return ((u + w) * ll + (u - w) * rr) / np.sqrt(2) + v * lr

    a, b = r.BRACKETS[n]
    root = brentq(
        lambda u: np.sum(wave(u).sum(1) ** 2) - 4, a / 1000, b / 1000, xtol=1e-15
    )
    return wave(root)


def test_neutral_rank_payments():
    for n in r.SIZES:
        y = packets(n, 448)
        assert abs(y @ y - 1) < 1e-12 and abs(y.sum() ** 2 - 2) < 1e-12
        assert not y[n:-n].any()
        h = np.pi**2 / (2 * n + 1) ** 2
        assert np.sum(np.diff(y) ** 2) < h
        z = packets(n, 449)
        assert abs(np.sum(z * z) / 2 - 1) < 1e-12
        assert not z[n:-n].any()
        assert abs(np.sum(z.sum(1) ** 2) - 4) < 2e-10
        assert abs(z.sum() ** 2 - 12) < 2e-10
        # Swap neighbouring ranks. Sum the squared differences only
        # for distinct spectator indices. Removing a contact can only help.
        kinetic = 0
        for j in range(len(z) - 1):
            d = z[j] - z[j + 1]
            d[j : j + 2] = 0
            kinetic += d @ d
        assert kinetic < h / 0.49


def test_centre_modes():
    u, shapes, data = r.shape_floor.exact_data()
    v = u / np.linalg.norm(u)
    # Independent neighbour lookup on ordered coordinates.
    ids = {(*y, i % 4): i for i, y in enumerate(shapes)}
    groups = np.zeros((4, 2))
    for i, y in enumerate(shapes):
        for k in range(4):
            for j, d in enumerate((-1, 1)):
                z = y.copy()
                z[k] += d
                target = ids.get((*(z - z[0]), i % 4))
                if target is not None:
                    groups[y.sum() % 4, j] += v[i] * v[target]
    assert abs(groups.sum() - r.motion() / data["norm"]) < 1e-12
    for n in r.SIZES:
        width = n - 33

        def wave(k):
            return (
                np.sqrt(2 / width)
                * np.sin(np.pi * np.outer(k, [1, 2]) / width)
                * ((k > 0) & (k < width))[:, None]
            )

        cost = np.zeros((2, 2))
        joint = np.zeros_like(cost)
        for phase in range(4):
            x = np.arange(-2, width + 2) + phase / 4
            y = wave(x)
            # Fixed fractional offsets need not give orthogonal modes.
            np.testing.assert_allclose((y.T @ y).diagonal(), 1, rtol=0, atol=1e-14)
            joint += np.sum(v[shapes.sum(1) % 4 == phase] ** 2) * y.T @ y
            for j, d in enumerate((-0.25, 0.25)):
                cost += groups[phase, j] * (np.eye(2) - y.T @ wave(x + d))
        np.testing.assert_allclose(joint, np.eye(2), rtol=0, atol=1e-14)
        assert abs(cost[0, 1]) + abs(cost[1, 0]) < 1e-12
        assert all(np.diag(cost) < 6.15 * np.pi**2 * np.array([1, 4]) / (32 * width**2))
        # Maximum distance of either end from centre for a span-24 shape.
        assert (
            max(abs(sum(s) / 4 - y) for s in combinations(range(25), 4) for y in s)
            == 17.25
        )


def test_result_and_tolerance():
    assert json.loads(json.dumps(r.report())) == json.loads(r.OUT.read_bytes())
    far, near = r.report()["trials"]
    for q, base, bonus in [("N", 376588, 10000), ("P", 593816, 5000)]:
        key = q + "_microprice_ceiling"
        assert far[key] - base < 230
        assert near[key] - base <= 42
        assert (near[key] - base) / bonus < 0.01
