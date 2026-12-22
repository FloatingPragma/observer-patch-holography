"""Audit every archived clock factor, including support between phase grid points."""

from hashlib import sha256
from itertools import product
import json
from math import fsum, isqrt, log

import numpy as np
import pytest

from . import phase

HERE = phase.HERE
BOOK = json.loads((HERE / "phase.json").read_bytes())
RECORDS = json.loads((HERE / "records.json").read_bytes())


def dyadic(values):
    """Represent all supplied binary64 entries exactly on one integer scale."""
    terms = [float(v).as_integer_ratio() for v in values]
    unit = max(d for _, d in terms)
    return unit, [n * (unit // d) for n, d in terms]


def certify(u, v, affine, separate):
    # For each marginal, p = (a + b cos(theta) + c sin(theta))/unit².
    # Use both independent phase choices and the opposite-phase constraint.
    values = [
        z for x, y in zip(u, v, strict=True) for z in (x.real, x.imag, y.real, y.imag)
    ]
    unit, ints = dyadic([*values, *affine, *separate])
    square = unit**2
    a, b, c, limits = [], [], [], []
    for offset, direction in ((0, 1), (4, -1)):
        x, y, r, s = ints[offset : offset + 4]
        a.append(x * x + y * y + r * r + s * s)
        b.append(2 * (x * r + y * s))
        c.append(2 * direction * (y * r - x * s))
        radius_sq = b[-1] ** 2 + c[-1] ** 2
        # Enclose both endpoints with outward integer rounding.
        radius = isqrt(radius_sq)
        radius += int(radius**2 < radius_sq)
        lo, hi = a[-1] - radius, a[-1] + radius
        assert 0 <= lo <= hi <= square
        limits.append((lo, hi))

    f, g, h, k = ints[8:12]  # 00, 01, 10, 11
    assert min(ints[8:]) > 0
    # Even a tiny floating nonaffinity must be covered. The residual
    # coefficient multiplies Pr(11), always in [0,1] under any coupling.
    extra = max(0, k - h - g + f)

    def projection(z):
        return (h - f) * z[0] + (g - f) * z[1]

    slack = (unit - f - extra) * square - projection(a)
    assert slack >= 0 and projection(b) ** 2 + projection(c) ** 2 <= slack**2

    # Conditional independence makes the expectation bilinear. The four
    # corners of the enclosing rectangle control the whole phase family.
    f, g, h, k = ints[12:]
    for left, right in product(*limits):
        weighted = (
            f * (square - left) * (square - right)
            + g * (square - left) * right
            + h * left * (square - right)
            + k * left * right
        )
        assert weighted <= unit * square**2


def paired(d):
    lookup = {
        (t, i, j): k
        for k, (t, i, j) in enumerate(zip(d["t"], d["i"], d["j"], strict=True))
    }
    assert len(lookup) == len(d["i"])
    indices = [
        (lookup[t, i, j], lookup[t, j, i]) for t, i, j in sorted(lookup) if i < j
    ]
    assert len(indices) * 2 == len(lookup)
    return np.asarray(indices)


def check_scores(saved, factors, observed, p):
    ll = np.log(factors)
    actual = fsum(
        line[2 * int(x) + int(y)] for line, (x, y) in zip(ll, observed, strict=True)
    )
    expected = fsum(
        (1 - a) * (1 - b) * v[0]
        + (1 - a) * b * v[1]
        + a * (1 - b) * v[2]
        + a * b * v[3]
        for v, (a, b) in zip(ll, p, strict=True)
    )
    assert saved["log_e"] == pytest.approx(actual, abs=1e-10)
    assert saved["expected"] == pytest.approx(expected, abs=1e-10)
    assert saved["informative"] == sum(max(v) - min(v) > 1e-9 for v in factors)


def test_receipt_and_control():
    assert set(BOOK["histories"]) == set(phase.ROOTS)
    assert BOOK["records"] == sha256((HERE / "records.json").read_bytes()).hexdigest()
    assert BOOK["plan"] == sha256((HERE / "PHASE_PLAN.md").read_bytes()).hexdigest()
    assert BOOK["cutoff"] == pytest.approx(log(8400), abs=1e-12)
    # At phase -pi/2 the first positive sign is certain. Exceeding unity
    # by even one binary64 spacing there must fail the support check.
    u = [0.5, 0.5]
    v = [0.5j, 0.5j]
    ones = [1.0] * 4
    certify(u, v, ones, ones)
    bad = [0.5, 0.5, np.nextafter(1.0, 2.0), np.nextafter(1.0, 2.0)]
    for a, b in ((bad, ones), (ones, bad)):
        with pytest.raises(AssertionError):
            certify(u, v, a, b)


@pytest.mark.parametrize("seed", phase.ROOTS)
def test_clock_factors(seed, monkeypatch):
    d = phase.clock.load(seed)
    indices = paired(d)
    np.testing.assert_array_equal(indices, phase.groups(d))
    assert len(indices) == RECORDS["histories"][seed]["pairs"]
    assert (abs(d["sign"]) == 1).all()
    np.testing.assert_allclose(abs(d["u"] + d["v"]) ** 2, d["p"], rtol=0, atol=1e-12)
    p = d["p"][indices, 0]
    assert ((p > 0) & (p < 1)).all()
    observed = d["sign"][indices] > 0
    saved = BOOK["histories"][seed]
    assert len(saved) == 7

    # Reconstruct the entire reciprocal design from settings alone.
    blinded = [
        phase.fit(p, d["u"][indices, k], d["v"][indices, k]) for k in range(1, 8)
    ]
    chosen = {"reciprocal": [], "separate": []}

    def track(fn, kind):
        def recorded(nominal, u, v):
            result = fn(nominal, u, v)
            chosen[kind].append(result.copy())
            return result

        return recorded

    monkeypatch.setattr(phase, "fit", track(phase.fit, "reciprocal"))
    monkeypatch.setattr(phase, "marginal", track(phase.marginal, "separate"))
    scores = phase.score(d)
    # With every measured sign reversed, all chosen factors must agree.
    switched = phase.score({**d, "sign": -d["sign"]})
    for kind, arrays in chosen.items():
        assert len(arrays) == 14
        for j in range(7):
            np.testing.assert_array_equal(arrays[j], arrays[j + 7])
            check_scores(saved[j][kind], arrays[j], observed, p)
            check_scores(scores[j][kind], arrays[j], observed, p)
            check_scores(switched[j][kind], arrays[j], ~observed, p)

    for j in range(7):
        u, v = d["u"][indices, j + 1], d["v"][indices, j + 1]
        a, B = phase.ellipse(u, v)
        # Use complex rotations to check the signs at both directional endpoints.
        for theta in (0.0, np.pi / 2, 1.71342):
            direct = abs(u + np.exp(1j * np.array([theta, -theta])) * v) ** 2
            predicted = a + B @ np.array([np.cos(theta), np.sin(theta)])
            np.testing.assert_allclose(predicted, direct, rtol=0, atol=1e-13)
        affine = chosen["reciprocal"][j]
        np.testing.assert_array_equal(affine, blinded[j])
        separate = chosen["separate"][j]
        # Reconstruct separate directional ratios without the pair helper.
        center = abs(u) ** 2 + abs(v) ** 2
        radius = 2 * abs(u * v)
        q = np.minimum(np.maximum(p, center - radius), center + radius)
        assert ((q > 0) & (q < 1)).all()
        single = np.stack(((1 - p) / (1 - q), p / q), axis=2)
        expected = (single[:, 0, :, None] * single[:, 1, None, :]).reshape(-1, 4)
        np.testing.assert_allclose(
            separate * (1 + phase.PAD), expected, rtol=1e-10, atol=1e-12
        )
        for args in zip(u, v, affine, separate, strict=True):
            certify(*args)
