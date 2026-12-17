"""All phases of both waiting detectors, with integer rank and sensitivity certificates."""

import json

import numpy as np

from . import wait_operator as w
from .test_material_rate import ORDER, PAIRS, delivered, turns


def gram(x, y):
    return x.T @ x + y.T @ y, x.T @ y - y.T @ x


def miss(x, y, detector):
    x, y = turns(x, y, ORDER)
    for j, pair in enumerate(PAIRS):
        if detector in pair:
            x[j] = y[j] = 0
    return x, y


def test_native_operators_and_held_rates():
    e, a = w.effects(), w.columns()
    assert e.shape == (2, 23, 8, 8)
    eye = np.eye(8, dtype=object)
    launch = np.zeros((45, 8), dtype=object)
    for j in range(8):
        launch[PAIRS.index((j, 8))] = eye[j]
    first = []
    for k in range(2):
        x, y = turns(launch, launch * 0, [8])
        for n in range(1, 24):
            x, y = miss(x, y, 8 + k)
            r, s = gram(x, y)
            scale = 4 ** (1 + 9 * n)
            if n == 1:
                first.append((r, s))
            effect = e[k, n - 1]
            for val, num in ((effect.real, r), (effect.imag, s)):
                np.testing.assert_allclose(
                    val, np.array(num / scale, float), atol=3e-14, rtol=0
                )
        q = (a.conj().T @ e[k] @ a).diagonal(axis1=-2, axis2=-1)
        np.testing.assert_allclose(q, w.m.survival(8 + k)[1:], atol=3e-14, rtol=0)
    assert np.array_equal(first[0][0] - first[1][0], 4**10 // 2 * eye)
    assert np.array_equal(first[0][1], first[1][1])
    report = w.report()
    stored = json.loads(w.OUT.read_bytes())
    # A platform can round a pseudoinverse weight to an adjacent dyadic.
    for row, ref in zip(report.pop("tail"), stored.pop("tail"), strict=True):
        assert row["mode"] == ref["mode"]
        for key in ("max_tail_error", "forecast_contrasts", "band"):
            np.testing.assert_allclose(row[key], ref[key], rtol=0, atol=3e-8)
    assert report == stored
    assert max(b["max_error"] for b in report["banks"]) < 0.000029
    for b in report["banks"]:
        if b["mode"] == "load":
            mid = 16037 if b["observer"] == "H" else 4958
            assert min(b["coherent_contrasts"]) > 0
            assert round(b["coherent_contrasts"][1] * 10**8) == mid


def orthogonal():
    # Columns after exposure and the isometric H split. Denominator sqrt(2) * 2**59.
    x, y = delivered()
    for z in (x, y):
        assert np.array_equal(z[:, 0] + z[:, 1], z[:, 3] + z[:, 4])
    # Remove projections onto the first three, rescaling by 4.
    real = np.array([[3, 0], [1, 0], [0, 3]], dtype=object)
    imag = np.array([[1, 0], [-1, 0], [0, -1]], dtype=object)
    u = 4 * x[:, [3, 5]] - x[:, :3] @ real + y[:, :3] @ imag
    v = 4 * y[:, [3, 5]] - y[:, :3] @ real - x[:, :3] @ imag
    return np.column_stack((x[:, :3], u)), np.column_stack((y[:, :3], v))


def row(x, y, stop):
    # Hermitian coordinates are the diagonal and upper triangle real, imaginary parts.
    r, s = gram(x, y)
    upper = np.triu_indices(5, 1)
    return np.r_[r.diagonal(), 2 * r[upper], 2 * s[upper]] * 4 ** (9 * (23 - stop))


def positive(a):
    # Fraction-free elimination. Positive pivots are positive leading determinants.
    last = 1
    while a.size:
        pivot = a[0, 0]
        assert pivot > 0
        b = pivot * a[1:, 1:] - np.outer(a[1:, 0], a[0, 1:])
        assert np.all(b % last == 0)
        a = b // last
        last = pivot


def test_information_and_error_bound():
    x0, y0 = orthogonal()
    norm = np.array([1, 1, 1, 4, 6], dtype=object)
    r, s = gram(x0, y0)
    assert np.array_equal(r, np.diag(norm) * (2 * 4**59))
    assert not np.any(s)
    q = 2 * np.outer(norm, norm)[np.triu_indices(5, 1)]
    metric = np.diag(np.r_[norm**2, q, q])
    assert metric.shape == (25, 25)
    banks = []
    for seat in (8, 9):
        x, y = x0, y0
        rows = []
        for n in range(1, 24):
            x, y = miss(x, y, seat)
            rows.append(row(x, y, n))
        banks.append(rows)

    scale = 2 * 4 ** (59 + 9 * 23)
    for h, y_count, c in ((13, 12, 4000), (23, 23, 270)):
        rows = np.stack([row(x0, y0, 0), *banks[0][:h], *banks[1][:y_count]])
        # Test c² RᵀR − metric > 0. Bounding every scaled rounding error by one
        # gives operator norm at most 25. Undo the row denominator only here.
        target = c**2 * (rows.T @ rows) - scale**2 * metric
        positive((target * 2**52) // scale**2 - 25 * np.eye(25, dtype=object))

    # All future rows are approximated within SLACK on any normalized input.
    early = np.stack([row(x0, y0, 0), *banks[0][: w.PREFIX], *banks[1][: w.PREFIX]])
    late = np.stack([*banks[0][w.PREFIX :], *banks[1][w.PREFIX :]])
    fitted = w.tail_weights(w.columns(), w.effects()).astype(object)
    error = fitted @ early - w.SCALE * late
    # Orthonormalizing divides each entry by a factor >=1.
    assert np.max(abs(error)) * 10 * 10**6 < w.SCALE * scale
    assert w.SLACK == 1e-6


def test_unlabelled_prefix_predictions():
    report = w.report()
    for t in report["tail"]:
        assert t["max_tail_error"] < 0.000015
        directions = [1, -1 if t["mode"] == "load" else 1, 1]
        assert np.all(np.array(t["forecast_contrasts"]) * directions > t["band"])
