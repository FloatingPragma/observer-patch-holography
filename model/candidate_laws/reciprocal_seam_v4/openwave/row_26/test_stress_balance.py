"""Compare local currents as operators, and the independent probe and entropy records."""

import json
import numpy as np
from . import stress_balance as m
from .history_check import compare


def chain(n, d):
    words = np.arange(d**n)
    eye = np.eye(len(words))
    p = np.array(
        [
            (eye - eye[words.reshape((d,) * n).swapaxes(i, i + 1).ravel()]) / 2
            for i in range(n - 1)
        ]
    )
    t = eye - (1 + 1j) * p
    for h in (0, 1):
        q = [2 * p[0]]
        g = eye
        for j in range(h, n - 1, 2):
            g = t[j] @ g
        for i in range(1, n - 1):
            a = i - (i - h) % 2
            b = 2 * i - 1 - a
            q.append(p[a] + 2 * t[a].conj().T @ p[b] @ t[a])
        q = np.array(q + [2 * p[-1]], complex)
        yield g, (q, *m.step(q, p, h))


def test_operator_cells_both_parities():
    for size, d in [(2, 3), (3, 3), (4, 3), (5, 3), (6, 2)]:
        turns = list(chain(size, d))
        for h, (gate, initial) in enumerate(turns):
            q, mom, j, k, active = initial
            q2, m2 = (gate.conj().T @ x @ gate for x in turns[1 - h][1][:2])
            # Dyadic complex coefficients, every column checked without a tolerance.
            for test in (
                q2 - q + np.diff(j, axis=0),
                m2 - mom + np.diff(k, axis=0),
                m2 + mom - j[:-1] - j[1:],
                q + q2 - k[:-1] - k[1:] - 4 * active,
            ):
                assert not test.any()
            pos = np.arange(size) - (size - 1) / 2
            shift = np.einsum("i,ijk->jk", pos, m2 - mom)
            assert np.array_equal(
                q.sum(axis=0),
                2 * active.sum(axis=0) + shift + size * (k[0] + k[-1]) / 2,
            )
            if size != 5 or h != 0:
                continue
            st = m.r.f.st
            pp = [(np.eye(243) - st.src.o.swaps(3)(i, i + 1)) / 2 for i in range(4)]
            effects = [pp[0]]
            for a, b in [(0, 1), (2, 1), (2, 3)]:
                t = np.eye(243) - (1 + 1j) * pp[a]
                effects.extend([pp[a], t.conj().T @ pp[b] @ t])
            effects.append(pp[-1])
            for sign in [0, 3, -3]:
                den = 25 - sign**2
                expect = (
                    25 * (q + q2) - 10 * sign * (mom + m2) + sign**2 * (k[:-1] + k[1:])
                )
                weights = np.rint(4 * m.tickets(sign / 5)).astype(int)
                assert np.array_equal(
                    2 * den * np.einsum("ij,jkl->ikl", weights, effects),
                    4 * np.einsum("ij,jkl->ikl", m.r.TICKETS, expect),
                )


def test_probabilities_and_blanks():
    expected = json.loads(m.OUT.read_bytes())
    compare(m.read(), expected, tuple(expected["cases"]["X"]))
    assert expected["calibrated_metric"] is expected["proper_pressure"] is None
    cases = expected["cases"]
    x, y = cases["X"], cases["Y"]
    assert x["trace"] == y["trace"] == [4 * m.UNIT] * 2
    assert x["wall"] == [3 * m.UNIT] * 2 and y["wall"] == [2 * m.UNIT] * 2
    assert (x["total"], y["total"]) == (7 * m.UNIT, 6 * m.UNIT)
    a, b, c = (cases[n] for n in ("minus", "plus", "marked"))
    assert a["trace"] == b["trace"] and a["wall"] == b["wall"]
    assert np.all(
        np.subtract(a["moment_change"], b["moment_change"]) == 8 * m.UNIT // 10
    )
    for key in a:
        assert abs(np.add(a[key], b[key]) - 2 * np.asarray(c[key])).max() <= 2
    assert a["slope"][1][-1] > 0 > a["slope"][2][-1]
    for row in cases.values():
        assert row["prediction"] == row["slope"]
        e, p, f = (np.array(row[k]) for k in ("energy", "pressure", "flux"))
        assert np.all(e >= p - 1) and np.all(e + p >= 2 * abs(f) - 2)
        for v in m.SPEED:
            # Every recorded selection has a nonnegative number of tickets.
            weights = 4 * m.tickets(v)
            assert np.allclose(weights, weights.round())
            assert np.all(weights.sum(axis=1) <= 4 * expected["budget"])


def test_direction_control():
    states, layers = m.trials()
    mirror = np.ix_(m.MIRROR, m.MIRROR)
    ref = m.r.channels(states["reference"])
    s = m.r.f.st.src.o.patch.prepare()[0]
    # Reflect the whole setup, beginning with B. Keep the positive chart direction fixed.
    inc = states["minus"] - states["plus"]
    odd = (-(m.r.channels(inc)) * np.log(ref)).sum(axis=1)
    signals = [m.tickets(v)[-1] @ odd / 600 for v in m.SPEED[1:]]
    assert abs(signals[0] - 16 * signals[1]) < 1e-13 and signals[1] > 0.00238
    q = []
    for age in range(2):
        data = m.readouts(inc[mirror], layers, 1 - age)
        # The first-reply decoder has an affine intercept. Here we subtract
        # two inputs explicitly before interpreting the probabilities.
        assert np.max(abs(data[0][:, :, 0])) < 1e-12
        hit = 4 * (data[0][:, :, 1] - data[0][:, :, 0])
        row = hit.ravel() @ m.r.f.EARLY
        q.append(row[::-1] if age == 0 else row)
        inc = layers[age] @ inc @ layers[age].conj().T
    # The reflected contrast moves right, with no trace on this visit.
    np.testing.assert_allclose(q, 0.8 * np.eye(5)[:2], atol=1e-12)
    for v, opposite in zip(m.SPEED[1:], signals[::-1], strict=True):
        z = m.r.TICKETS[-1] @ (q[0] + q[1]) / 2
        assert abs(s * (1 - v) / (1 + v) * z / 600 - opposite) < 1e-12
