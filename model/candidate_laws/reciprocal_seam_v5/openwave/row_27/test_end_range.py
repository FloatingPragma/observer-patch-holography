"""Check the native guide, held experiments and a rational lower bound on rank."""

import json
from fractions import Fraction as F
from itertools import pairwise
from math import exp, isqrt

import numpy as np
import pytest

from . import end_range as er

RECORD = json.loads(er.OUT.read_bytes())
REG = er.wave.registration()


def test_registration_and_clock():
    assert RECORD["manifest"] == REG["manifest_sha256"]
    assert RECORD["central"] == REG["central_sha256"]
    assert RECORD["homes"] == REG["homes"] == er.wave.PATH
    assert RECORD["seed"] == er.SEED
    assert [a["field"] for a in RECORD["arms"]] == [None, -1, 0]
    assert RECORD["local_n"] == er.TRAIN_N and RECORD["transfer_n"] == er.HELD_N
    assert RECORD["local_error"] == er.TRAIN_EPS
    assert RECORD["transfer_error"] == er.HELD_EPS
    assert (
        2
        * er.BANKS
        * exp(-2 * min(er.TRAIN_N * er.TRAIN_EPS**2, er.HELD_N * er.HELD_EPS**2))
        < 1e-6
    )
    # Independent opening order. In each direction count drops in link slots.
    depths = REG["depths"]
    assert (
        1 + sum(a > b for a, b in pairwise(depths)),
        1 + sum(a < b for a, b in pairwise(depths)),
    ) == (5, 7)


def lower(x):
    """Lower square root on an integer grid."""
    q = 10**9
    return F(isqrt(x.numerator * q**2 // x.denominator), q)


def check_rank(counts, k=12):
    """Integer Gram certificate. The numerical eigenvectors only propose a subspace."""
    total = er.TRAIN_N
    eps = F(1, 80000)
    unit = 10**8
    n = len(counts)
    real, imag, errors = [unit], [0], [F(0)]
    acc, x, y = F(0), 1, 0
    for i, (p, px, mx, py, my) in enumerate(counts[:-1]):
        # 2 * total times the complex quadrature. Use its 1-norm in error bounds.
        a, b = px - mx, my - py
        if not i:
            h, c, d = p, a, b
        u, v = 4 * h * p + c * a + d * b, c * b - d * a
        zlo = F(max(abs(u), abs(v)), 4 * total**2)
        ez = (
            eps
            * (
                F(h + p, total)
                + F(1415, 1000) * F(abs(a) + abs(b) + abs(c) + abs(d), 2 * total)
            )
            + 3 * eps**2
        )
        assert zlo > ez
        if i:
            acc += ez / (zlo - ez)
        x, y = x * u + y * v, y * u - x * v

        # Floor each absolute component of the reconstructed moment times unit.
        def component(w, p=p, x=x, y=y):
            return (1 if w >= 0 else -1) * isqrt(
                unit**2 * p * w**2 // (total * (x * x + y * y))
            )

        real.append(component(x))
        imag.append(component(y))
        radius = lower(F(p, total) - eps)
        assert radius > 0
        errors.append(
            eps / (2 * radius) + (lower(F(p, total)) + F(1, 10**9)) * acc + F(2, unit)
        )
    inds = np.arange(n)[None, :] - np.arange(n)[:, None]
    assert max(sum(errors[abs(int(j))] for j in row) for row in inds) < F(1, 10)
    re = np.array(real, dtype=object)[abs(inds)]
    im = np.array(imag, dtype=object)[abs(inds)] * np.sign(inds)
    basis = np.linalg.eigh(np.asarray(re + 1j * im, complex))[1][:, -k:]
    # Certify positive definiteness of V*(G_rounded - .1 I)V by diagonal dominance.
    re -= np.eye(n, dtype=int) * (unit // 10)
    s, t = [
        np.rint(block * 10**6).astype(int).astype(object)
        for block in (basis.real, basis.imag)
    ]
    m, l = re @ s - im @ t, re @ t + im @ s
    a, b = s.T @ m + t.T @ l, s.T @ l - t.T @ m
    assert np.all(2 * a.diagonal() > (abs(a) + abs(b)).sum(axis=1))


@pytest.mark.parametrize("arm", RECORD["arms"])
def test_counted_prediction(arm):
    check_rank(arm["home"])
    observed = np.array(arm["home"]) / er.TRAIN_N
    received = np.array(arm["transfer"]) / er.HELD_N
    data = er.infer(observed, received)
    assert data["resolved_dimension"] == 12
    assert data["arrival"] == [5, 7]
    assert data["held"] == 84
    assert data["closest_other_shift_error"] > 0.0119
    assert data["max_held_error"] < 0.00049
    for key, value in data.items():
        np.testing.assert_allclose(value, arm[key], atol=1e-9, rtol=0)
    guide = er.wave.Guide(REG, arm["field"])
    local, remote = er.follow(guide)
    assert abs(local - observed).max() < er.TRAIN_EPS
    assert abs(remote - received).max() < er.HELD_EPS
    # Alter every reserved entry. The prediction and lag do not use them.
    erased = np.full_like(received, 0.5)
    erased[0, 10] = received[0, 10]
    erased[1, :22:2] = received[1, :22:2]
    other = er.infer(observed, erased)
    assert other["arrival"] == data["arrival"]
    np.testing.assert_allclose(other["waveform"], data["waveform"], atol=1e-10, rtol=0)
    assert other["max_held_error"] > 0.4


@pytest.mark.parametrize("field", [None, -1, 0])
def test_full_closed_sector(field):
    guide = er.wave.Guide(REG, field)
    sharp, seen = er.follow(guide, phase=0.73)
    start, step, _, _ = er.fit(sharp, 0)
    assert len(start) == 12
    envelope = er.pulse(start, step)
    u = guide.matrix(3)
    # Each site interrogated at its incident contact, no common terminal operation.
    for n in range(1, er.HELD + 1):
        a = guide.matrix(3 * n - 2)
        c = guide.matrix(3 * n)
        out = abs(c[-1, 0]) ** 2
        back = abs(a[0, -1]) ** 2
        np.testing.assert_allclose([out, back], seen[:, n - 1], atol=2e-12, rtol=0)
        if n <= er.STOPS:
            assert abs(abs(a[0, 0]) ** 2 - sharp[n - 1, 0]) < 1e-12
    for k, row in zip((5, 7), seen, strict=True):
        np.testing.assert_allclose(er.schedule(envelope, k), row, atol=1e-9, rtol=0)
        assert row[k - 1] > 0.00048 and max(row[: k - 1]) < 1e-20
    m = er.moments(sharp, 0)[0]
    phase = u[0, 0].conjugate() / abs(u[0, 0])
    for n, w in enumerate(m):
        assert abs(np.linalg.matrix_power(phase * u, n)[0, 0] - w) < 1e-11
    marked, _ = er.follow(guide, mark=True)
    with pytest.raises(ValueError, match="quadrature"):
        er.fit(marked, 0)


def test_shape_is_not_a_clock():
    # Same calibrated delay, different transmission despite the near-identical first hit.
    _, minus, zero = [np.array(arm["transfer"]) / er.HELD_N for arm in RECORD["arms"]]
    assert abs(minus[0, 4] - zero[0, 4]) < 2 * er.HELD_EPS
    assert minus[0, 7] - zero[0, 7] > 0.15
    # No arbitrary lag within the launch window can equate their full waveforms.
    for shift in range(-10, 11):
        assert max(abs(minus[0, 10:30] - zero[0, 10 + shift : 30 + shift])) > 0.06
    with pytest.raises(ValueError, match="unique shift"):
        er.compare(0.5, np.full(11, 0.5), er.HELD_EPS)


def test_same_front_without_interference():
    # Repeated unread position copies give the same earliest transmission.
    for arm in RECORD["arms"]:
        guide = er.wave.Guide(REG, arm["field"])
        a, b, c = [abs(g) ** 2 for g in guide.steps]
        marked = c @ b @ a
        unmarked = er.follow(guide)[1]
        for first, i, j in ((5, 11, 0), (7, 0, 11)):
            p = np.linalg.matrix_power(marked, first)[i, j]
            assert abs(p - unmarked[int(i == 0), first - 1]) < 1e-12
        assert np.linalg.matrix_power(marked, 8)[11, 0] < 0.0063
        assert arm["transfer"][0][7] / er.HELD_N > 0.22


def test_interior_mirrors():
    guide = er.wave.Guide(REG, None)
    expected = RECORD["colour_mirrors"]
    assert len(expected) == 8
    for obs, replay in zip(expected, er.mirrors(guide), strict=True):
        assert obs == pytest.approx(replay, abs=1e-13)
        src, j = obs["sender"], obs["target"]
        v = np.zeros(12, dtype=int)
        v[src] = 1
        # Exact path counts, ignoring phases. Preserve only possible joint hits.
        tagged = []
        opportunities = []
        local = 0
        for event in range(33):
            active = guide.calendar[event % 3]
            for k in active:
                v[k] = v[k + 1] = v[k] + v[k + 1]
                for _, w in tagged:
                    w[k] = w[k + 1] = w[k] + w[k + 1]
            if src in active or src - 1 in active:
                opportunities.extend((event // 3, date, w[src]) for date, w in tagged)
            if j in active or j - 1 in active:
                local += 1
                w = np.zeros(12, dtype=int)
                w[j] = v[j]
                tagged.append((local, w))
        d = abs(src - j)
        assert obs["scanned"] == len(opportunities)
        assert next(t for t in opportunities if t[-1]) == (d, obs["target_visit"], 1)
        assert obs["extra_visits"] == d and obs["earlier_max"] < 1e-25
        assert obs["joint"] == pytest.approx(2.0 ** (-2 * d - 1), rel=1e-11, abs=0)


def test_homogeneous_projection():
    from ..world.frames import frames

    data = RECORD["colour_mirrors"]
    for sender, slope in ((0, 1), (11, -1)):
        x = [r["extra_visits"] for r in data if r["sender"] == sender]
        np.testing.assert_array_equal(np.diff(x), [slope] * 3)
    _, views = frames()
    assert len(views) == 28
    for chart, _, view in views:
        points = np.array([view[home] for home in er.wave.PATH])
        left, right = np.diff(points[1:5], axis=0)[[0, 2]]
        np.testing.assert_array_equal(left, [0, -(chart % 2), 0])
        np.testing.assert_array_equal(right, [0, 2 + chart % 2, 0])
        assert len(set(map(tuple, points))) == (8 if chart % 2 == 0 else 12)


def determinant():
    """Coefficients of det(I - 2 z U) for the colour pilot with common phase removed."""
    guide = er.wave.Guide(REG, None)
    eye = np.eye(12, dtype=int).astype(object)
    r, s = eye.copy(), 0 * eye
    for layer in guide.calendar:
        x, y = 2 * r, 2 * s
        for j in layer:
            a, b = r[j] - r[j + 1], s[j] - s[j + 1]
            x[j], x[j + 1] = x[j] - a + b, x[j + 1] + a - b
            y[j], y[j + 1] = y[j] - a - b, y[j + 1] + a + b
        r, s = x, y
    # r+i s = 8 U after stripping the common electric phase.
    ideal = np.asarray(r + 1j * s, complex) / 8
    actual = guide.matrix(3)
    np.testing.assert_allclose(
        actual, ideal * (actual[0, 0] / ideal[0, 0]), atol=1e-13, rtol=0
    )
    x, y = eye.copy(), 0 * eye
    d = [(1, 0)]
    for k in range(1, 13):
        x, y = r @ x - s @ y, s @ x + r @ y
        pair = []
        for z in (x, y):
            c, rem = divmod(-z.trace(), k * 4**k)
            assert rem == 0
            z += (c * 4**k) * eye
            pair.append(c)
        d.append(tuple(pair))
    assert not (x.any() or y.any())
    return d


def test_colour_clock_every_age():
    d = determinant()
    # First coefficients of the reciprocal polynomial modulo 32 in Z[i].
    b = [(1, 0)]
    for _ in range(60):
        x = y = 0
        for (r, s), (u, v) in zip(d[1:], reversed(b), strict=False):
            x -= r * u - s * v
            y -= r * v + s * u
        b.append((x % 32, y % 32))
    assert b[12:24] == b[44:56]
    assert all(x % 16 or y % 16 for x, y in b)
    square = [x * x + y * y for x, y in b]
    valuation = [(z & -z).bit_length() - 1 for z in square]
    assert max(valuation) <= 7

    def possible(i, j):
        i, j = sorted((i, j))
        return (
            j - i <= 3
            and valuation[j] - valuation[i] == 2 * (j - i)
            and (square[j] - 4 ** (j - i) * square[i]) % 32 == 0
        )

    # Any missed triple would repeat with both start indices below 50.
    for n in range(12 + 3 + 32):
        for m in range(max(n - 3, 0), n + 4):
            for stride in range(1, 5):
                if all(possible(n + k, m + stride * k) for k in range(3)):
                    assert (m, stride) == (n, 1)


def test_finite_affine_match():
    # Separate analysis of the transfer records, including the held controls.
    for arm in RECORD["arms"]:
        front, back = np.array(arm["transfer"]) / er.HELD_N
        errors = sorted(
            (max(abs(front[10:13] - back[j : j + 3 * s : s])), j + 1, s)
            for j in range(48)
            for s in range(1, 24)
            if j + 2 * s < 48
        )
        assert errors[0][1:] == (13, 1)
        assert errors[0][0] < 2 * er.HELD_EPS
        assert errors[1][0] > 0.0081
        # Permit decimation on both clocks. Compare all eight-point return series.
        for a in range(1, 6):
            eight = sorted(
                (
                    max(abs(front[10 : 10 + 8 * a : a] - back[j : j + 8 * s : s])),
                    j + 1,
                    s,
                )
                for j in range(48)
                for s in range(1, 7)
                if j + 7 * s < 48
            )
            assert eight[0][1:] == (13, a)
            assert eight[0][0] < 2 * er.HELD_EPS
            assert eight[1][0] > 0.0199
