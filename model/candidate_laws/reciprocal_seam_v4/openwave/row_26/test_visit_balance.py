"""Interval checks of all stationary lines and the full positive temperature ray."""

import json
import math

from mpmath import iv
import numpy as np
from scipy.linalg import expm
from scipy.special import softmax

from . import visit_balance as m

RESULT = json.loads(m.OUT.read_bytes())


def norm(v):
    return iv.sqrt(sum(abs(x) ** 2 for x in v))


def advance(v, swap, field):
    """Rebuild exp(-iH) by the two electric readings on each transposition."""
    g = iv.pi / 4
    out = []
    for i, j in enumerate(swap):
        x, y = field[i], field[j]
        if i == j:
            out.append(iv.exp(-1j * x) * v[i])
        else:
            d = (x - y) / 2
            w = iv.sqrt(g * g + d * d)
            phase = iv.exp(-1j * (g + (x + y) / 2))
            out.append(
                phase * (iv.cos(w) * v[i] + 1j * iv.sin(w) / w * (g * v[j] - d * v[i]))
            )
    return out


def verify_lines():
    guide, _, frames, _ = m.basis()
    assert len(guide.words) == 12
    field = [iv.mpf(sum(i * i for i in f)) / 108 for f in guide.fluxes]
    assert all(x < 0.019 for x in field)
    tr = []
    for swap in guide.swaps:
        tr.append(sum(1 for i, j in enumerate(swap) if i == j))
    assert tr == [2, 2, 2]
    phases = []
    for k, angle in enumerate(RESULT["sweep_angles"]):
        z = iv.exp(-1j * (iv.mpf(angle) / m.UNIT))
        assert all(abs(z - a) > 0.003 for a in phases)
        phases.append(z)
        v = [iv.mpc(iv.mpf(x.real), iv.mpf(x.imag)) for x in frames[0][:, k]]
        v = [t / norm(v) for t in v]
        start = v
        for j, perm in enumerate(guide.swaps):
            odd = norm([v[i] - v[t] for i, t in enumerate(perm)]) ** 2 / 4
            price = (
                sum(e * abs(t) ** 2 for e, t in zip(field, v, strict=True))
                + iv.pi / 2 * odd
            )
            assert abs(price - iv.mpf(RESULT["price_per_line"][k][j]) / m.UNIT) < 1e-11
            v = advance(v, perm, field)
        assert norm([t - z * q for t, q in zip(v, start, strict=True)]) < 2e-12
    # Eigenvalue residual / separation bounds the sine of the angle.
    assert 1e-11 + 2 * 1.6 * 2e-12 / (0.003 - 2e-12) < 1e-8


def test_certified_modes():
    old = iv.dps
    try:
        iv.dps = 28
        verify_lines()
    finally:
        iv.dps = old


def enclosed():
    # Allow even 1e-7 in either mean.
    return [
        (
            iv.mpf([a - 100000, a + 100000]) / m.UNIT,
            iv.mpf([c - 100000, c + 100000]) / m.UNIT,
        )
        for a, _, c in RESULT["price_per_line"]
    ]


def test_all_nonnegative_visit_weights():
    pairs = enclosed()
    base = pairs[2][1]
    items = [
        (c - a, c - base if k != 2 else iv.mpf(0)) for k, (a, c) in enumerate(pairs)
    ]
    # f(0)=0 by equal traces. Show the derivative is positive near zero.
    assert sum(-d * t * iv.exp(-iv.mpf([0, 0.1]) * t) for d, t in items) > 0
    # The slowest term dominates past the last finite interval.
    assert (
        items[2][0]
        - sum(abs(d) * iv.exp(-40 * t) for j, (d, t) in enumerate(items) if j != 2)
        > 0.00025
    )
    assert all(t > 0.21 for j, (_, t) in enumerate(items) if j != 2)
    stack = [(0.1, 40)]
    while stack:
        lo, hi = stack.pop()
        bound = sum(d * iv.exp(-iv.mpf([lo, hi]) * t) for d, t in items)
        if bound > 0.0001:
            continue
        mid = (lo + hi) / 2
        assert hi - lo > 1e-6
        stack.extend([(lo, mid), (mid, hi)])


def test_unique_supported_preparation():
    beta = iv.mpf([0.007505098, 0.007505100])
    for gamma, sign in ((0.018, 1), (0.021, -1)):
        f = sum(
            (c - a) * iv.exp(-beta * (2 * a + c) / 3 - gamma * (c - a))
            for a, c in enclosed()
        )
        assert sign * f > 0
    assert RESULT["measured_gravity"] is None


def test_held_response_and_replay():
    assert m.read() == RESULT
    _, h, frames, _ = m.basis()
    # The derivative of the sweep phase is measured with a duration change.
    kets = frames[0]
    for j in range(3):

        def evolve(t):
            r = kets
            for i, v in enumerate(h):
                r = expm(-1j * (1 + (t if i == j else 0)) * v) @ r
            return (kets.conj().T @ r).diagonal()

        estimate = -np.angle(evolve(1e-5) / evolve(-1e-5)) / 2e-5
        np.testing.assert_allclose(
            estimate,
            np.array(RESULT["price_per_line"])[:, j] / m.UNIT,
            atol=2e-10,
            rtol=0,
        )
    a = np.array(RESULT["price_per_line"]) / m.UNIT
    d = a[:, 2] - a[:, 0]
    beta = RESULT["beta"] / m.UNIT
    for key, y in (("equal_visits", 0), ("constrained", RESULT["gamma"] / m.UNIT)):
        p = softmax(-beta * a.mean(1) - y * d)
        assert abs(d @ p - (0 if y else 0.000010708864)) < 2e-12
        for i in range(11):
            entropy_slope = math.log(p[-1] / p[i])
            expected = beta * (a[i].mean() - a[-1].mean()) + y * (d[i] - d[-1])
            assert abs(entropy_slope - expected) < 1e-12
    a, b = [RESULT[k]["measurements"][0] for k in ("constrained", "equal_visits")]
    assert (a[2] - b[2]) / m.UNIT > 23e-6
