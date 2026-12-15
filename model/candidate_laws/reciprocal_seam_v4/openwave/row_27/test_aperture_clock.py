"""Replay the signed experiments independently through the required first arrivals."""

from itertools import product
import json

import pytest
import sympy as sp

from . import aperture_clock as a
from . import fork_light as f


def test_mirrors_and_receipt():
    saved = json.loads(a.OUT.read_bytes())
    assert saved == json.loads(json.dumps(a.replay(), default=str))
    rows = json.loads(f.OUT.read_bytes())["ports"] | saved["extra_ports"]
    bank, d, lap = a.chart(f.cached(rows))
    heads = [bank[:, :2], bank[:, 2:3], bank[:, 3:4]]
    for i, tx in enumerate(heads):
        x, y = [m for j, m in enumerate(heads) if i != j]

        def run(alpha, beta):
            out = []
            p, q = tx, tx * 0
            kick = alpha * x[:, 0] * x[:, 0].T + beta * y[:, 0] * y[:, 0].T
            for _ in range(7):
                p = p - lap * q / 3
                q = q + d * p
                out.append(tx.T * q)
                p = p + kick * q
            return out

        z = run(0, 0)
        tt = [n for n in saved["single_onsets"][i] if n]
        for idx, t in enumerate(tt):
            data = run(1 - idx, idx)
            assert data[: t - 1] == z[: t - 1] and data[t - 1] != z[t - 1]
            if i == 0:
                label = ("P_echo_4", "R_echo_6")[idx]
                assert data[t - 1] - z[t - 1] == sp.Matrix(saved[label])
        signs = {key: run(*key) for key in product((-1, 1), repeat=2)}
        mixed = [
            sum((s * r * m[j] for (s, r), m in signs.items()), z[0] * 0) / 4
            for j in range(7)
        ]
        assert mixed[:6] == [z[0] * 0] * 6 and mixed[6][0, 0] == sp.Rational(1, 472392)
        if i == 0:
            assert mixed[6] == sp.Matrix(saved["mixed_7"])


def test_turns_rates_and_held_consistency():
    # Synthetic calibration controls. Include time spent at either mirror.
    c = sp.Matrix([1, sp.Rational(3, 2), sp.Rational(1, 2)])
    w = [1, 2, 3]
    lengths = sp.Matrix([[0, 2, 3], [2, 0, 2], [3, 2, 0]])

    def clocks(scale, wait, dist):
        t = [
            [0 if i == j else (2 * dist[i, j] + wait[j]) / scale[i] for j in range(3)]
            for i in range(3)
        ]
        mixed = [(sum(dist) / 2 + sum(wait) - wait[i]) / scale[i] for i in range(3)]
        return t, mixed

    t, mixed = clocks(c, w, lengths)
    assert a.calibrate(t, mixed) == {
        "rates": list(c),
        "turns": w,
        "legs_HP_HR_PR": [2, 3, 2],
    }
    # A fixed latency charged once per sender can be hidden by the turn and leg.
    lag = sp.Matrix([1, 0, 1])
    delayed = sp.Matrix([1, 1, 1])
    dist = lengths.copy()
    for i, j in ((0, 1), (0, 2), (1, 2)):
        dist[i, j] = dist[j, i] = dist[i, j] - (lag[i] + lag[j]) / 2
    ts, ms = clocks(delayed, list(lag), dist)
    assert all(
        ts[i][j] + lag[i] == a.replay()["single_onsets"][i][j]
        for i, j in product(range(3), repeat=2)
        if i != j
    )
    assert [ms[i] + lag[i] for i in range(3)] == [7, 7, 7]
    mixed[1] += sp.Rational(1, 10)
    with pytest.raises(ValueError, match="Disagreement"):
        a.calibrate(t, mixed)
    # Six singles are compatible with unequal clocks and a shorter H to R leg.
    other = lengths.copy()
    other[0, 2] = other[2, 0] = sp.Rational(5, 2)
    t, mixed = clocks(sp.Matrix([1, sp.Rational(5, 4), 1]), [1, 0, 1], other)
    assert t == a.replay()["single_onsets"] and mixed == [
        sp.Rational(15, 2),
        sp.Rational(34, 5),
        sp.Rational(15, 2),
    ]


def test_invariant_and_delayed_copy():
    data = a.replay()
    d, p, r, x = [
        sp.Matrix(data[k]) for k in ("first_at_H", "P_echo_4", "R_echo_6", "mixed_7")
    ]
    left, right = sp.Matrix([[2, 3], [1, 2]]), sp.Matrix([[5, -2], [1, 1]])
    aa, bb = sp.Rational(-3, 7), sp.Rational(21, 4)
    transformed = [left * m * right for m in (d, aa * p, bb * r, aa * bb * x)]
    assert a.observables(*transformed) == (
        sp.Rational(20102, 511503),
        sp.Rational(8630712, 170501),
    )
    fake = p / 36
    assert fake[0, 0] == r[0, 0] and a.observables(d, p, fake, x)[0] == 0
    # Each entry may vary in this closed interval without losing independence.
    both = sp.Matrix.hstack(p[:, 0], r[:, 0])
    e = sp.Rational(1, 2000000)
    assert abs(both.det()) > e * sum(map(abs, both)) + 2 * e**2
    assert 2 * e < min(p[0, 0], r[0, 0], x[0, 0], abs(fake[1, 0] - r[1, 0]))
