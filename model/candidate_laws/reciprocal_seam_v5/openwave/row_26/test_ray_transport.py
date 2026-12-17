"""Integer propagation, a camera calibration obstruction, and two blinded checks."""

import json
from functools import cache
from itertools import combinations

import numpy as np

from . import joint_ray as joint
from . import ray_transport as ray
from .test_held_phase import rank_mod
from .test_untagged import LINKS, path

BASIS = list(combinations(range(10), 2))
LINKS_TEN = (*LINKS, (7, 8), (8, 9))
STEPS = ((6, 1), (5, 7, 0), (3, 8), (4, 2))
INDEX = [2 * k + i for k in (0, 1, 2, 3, 5) for i in (0, 1)]


def lookup(a, b):
    return BASIS.index(tuple(sorted((a, b))))


def swap(k):
    ends = list(range(10))
    i, j = LINKS_TEN[k]
    ends[i], ends[j] = j, i
    return [lookup(ends[a], ends[b]) for a, b in BASIS]


def effects(a, b, real, imag):
    """Unnormalized Hermitian forms. Use the two actual seats, no readout swaps."""
    rows = [i for i in range(10) if i not in (a, b)]
    first, second = ([lookup(k, i) for i in rows] for k in (a, b))
    shared = [lookup(a, b)]

    def pair(x, y):
        v, w = real[x].T, imag[x].T
        return np.array([v @ real[y] + w @ imag[y], v @ imag[y] - w @ real[y]])

    h, t, d = pair(first, first), pair(second, second), pair(shared, shared)
    r, i = pair(first, second)
    yield np.array([r + r.T, i - i.T])
    yield np.array([i + i.T, r.T - r])
    yield h - t
    yield h + t
    yield d


def initial():
    v = np.zeros((2, 45, 12), dtype=object)
    for k, name in enumerate(("centre", "plus")):
        word = (*ray.probe.radii.BALANCED[name], 0, 2, 4, 6)
        for j in range(3):
            x = np.array(path(j, word), dtype=object)
            for h in range(2):
                rows = [lookup(8 + h, a) for a in range(8)]
                v[:, rows, 6 * k + 2 * j + h] = x
    return v


@cache
def exact():
    x, y = initial()
    swaps = [swap(k) for layer in STEPS for k in layer]
    den = 2 * 4**58
    stops = []
    for n in range(20):
        for s in swaps:
            dx, dy = x - x[s], y - y[s]
            x, y = 2 * x - dx + dy, 2 * y - dx - dy
            den *= 4
        ports = [8, 6] if n < 9 else [6]
        stops.append((den, {a: list(effects(a, a + 1, x, y)) for a in ports}))
    return stops


def design_rows(effect):
    x, y = effect[:, INDEX][:, :, INDEX]
    assert np.array_equal(x, x.T) and np.array_equal(y, -y.T)
    j, k = np.triu_indices(10, 1)
    return [*x.diagonal(), *x[j, k], *y[j, k]]


def test_first_possible_complete_record():
    v, w = initial()
    trace = np.array([v.T @ v + w.T @ w, v.T @ w - w.T @ v])
    rows = [design_rows(trace)]
    for _, ports in exact():
        rows.extend(design_rows(e) for e in ports[6])
    assert len(rows) == 101
    assert rank_mod(rows[:-5]) == 96
    assert rank_mod(rows) == 100
    assert np.linalg.matrix_rank(joint.survey()[:20, 1].reshape(-1, 100)) == 100
    assert np.linalg.matrix_rank(joint.survey(False)[:24, 1].reshape(-1, 100)) <= 25


def scaled(effects, mixture):
    """Twice the opposite-pole coefficients, with the mixture in units of 1/64."""
    a, b = np.arange(0, 12, 2), np.arange(1, 12, 2)
    return np.array(
        [
            [mixture @ row for row in (2 * x[a, b], -2 * y[a, b], x[a, a] - x[b, b])]
            for x, y in effects[:3]
        ],
        dtype=object,
    )


def det(m):
    (a, b, c), (d, e, f), (g, h, i) = m
    return a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)


def impossible(a, b):
    """If c is the real cube root of det A / det B it must solve det(A-cB)=0."""
    da, db = det(a), det(b)
    assert da and db
    # det(A-tB) = da + u*t + v*t^2 - db*t^3
    u2 = det(a - b) - det(a + b) + 2 * db
    v2 = det(a - b) + det(a + b) - 2 * da
    return u2**3 * db + v2**3 * da != 0


def test_opposite_polars():
    expected = ray.response(ray.experiment())
    for n, (d, ports) in enumerate(exact()[:9]):
        for j, a in enumerate((8, 6)):
            rows = [scaled(ports[a], v) for v in (ray.mixture() * 64).astype(int)]
            actual = np.array(rows, float) / float(128 * d)
            np.testing.assert_allclose(actual, expected[n, :, j], atol=1e-13, rtol=0)
            if a == 6 and not n:
                assert all(not det(m) for m in rows)
                assert all(np.linalg.matrix_rank(m) == 1 for m in actual)
                continue
            assert impossible(*rows[:2])
            if not n:
                assert np.array_equal(rows[2], rows[3])  # redistribution invisible here
            else:
                assert impossible(*rows[2:])


def test_absent_bridge_and_marked_launch():
    rot = np.array([[1, 0, 0], [0, 0, 1], [0, -1, 0]])
    for n, ports in enumerate(ray.response(ray.experiment(False)), 1):
        assert abs(ports[:, 1]).max() < 1e-13
        assert abs(ports[:, 0] - np.linalg.matrix_power(rot, n)).max() < 1e-13
    # An unread placement mark on HY just after launch removes both
    # transverse differences without changing either Z input.
    occ = ray.probe.hardware()[0]
    before = ray.starts()
    v = np.linalg.matrix_power(ray.probe.hardware()[2][True][0], ray.STOP)
    full = ray.readout(v @ before)
    assert np.allclose((occ[:, 8, None] * abs(before[:, :24]) ** 2).sum(axis=0), 0.5)
    marked = full.copy()
    marked[:4] = (full[4] + full[5]) / 2
    deltas = ray.response(np.einsum("ml,slpao->mspao", ray.mixture(), marked))
    assert abs(deltas[..., :2]).max() < 1e-13
    np.testing.assert_allclose(marked[4:], full[4:], atol=2e-14, rtol=0)
    assert np.linalg.matrix_rank(deltas[0, 1], tol=1e-12) == 1


def test_exact_nonexclusion_for_distinct_gains():
    x = np.array([[1, 2, 3], [0, -3, 1], [2, -1, 1]], dtype=object)
    y = np.array([[1, 1, 1], [0, 1, 1], [1, 0, 1]], dtype=object)
    rot = np.array([[0, 0, -1], [0, 1, 0], [1, 0, 0]], dtype=object)
    for sign in (1, -1):
        assert not impossible(3 * x @ rot @ y, sign * x @ y)


def test_held_mixture_and_counts():
    data = json.loads(ray.OUTPUT.read_text())
    registration = ray.probe.prepare()
    assert all(data[k] == registration[k] for k in ("manifest", "extract"))
    assert data["homes"] == list(ray.probe.HOMES)
    assert data["seed"] == ray.SEED and data["trials"] == 2**30
    assert data["stop"] == 4
    n = data["trials"]
    p = np.array(data["counts"]) / n
    controls = np.array(data["held"]) / n
    for x in (p, controls):
        assert np.min(x) >= 0 and np.all(x.sum(axis=-1) == 1)
    # Check the stored draws against the laws, not the sampling library.
    assert abs(p - ray.experiment()[3]).max() < 0.0001
    err = abs((p[:, :2] + p[:, 2:4] + p[:, 4:6]) / 3 - controls)
    assert err.size == 192 and err.max() < 0.000048
    assert abs(err.max() - data["max_frequency_error"]) < 1e-14
    eps = data["simultaneous_tolerance"]
    assert 528 * np.exp(-n * eps**2) <= 1.00000001e-6
    m = ray.response(p)
    assert abs(m - ray.response(ray.experiment()[3])).max() < eps
    for j in range(4):
        a, b = m[2 * (j // 2) : 2 * (j // 2) + 2, j % 2]
        recorded = data["calibration"]["values"][j]
        lo, hi, gap, tol = ray.ray_margin(a, b, eps)
        np.testing.assert_allclose(recorded, [lo, hi, gap, tol], atol=1e-12, rtol=0)
        assert (gap > tol) == (j < 2)
        if j < 2:
            assert gap >= (0.00317 if j == 0 else 0.00219)
            assert tol < 0.000856
