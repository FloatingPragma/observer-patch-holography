"""Compare exact routing and replay against unrestricted propagation."""

from fractions import Fraction as F
import json
from math import isqrt

import numpy as np
import pytest

from . import through_move as t

base = json.loads(t.m.OUT.read_bytes())
data = json.loads(t.OUT.read_bytes())
grid = 10**9
e = 11100


def limits(pair):
    x, y = pair
    a = isqrt((x * x + y * y) * grid**2 // t.m.Q**2)
    return max(0, a - e) ** 2, (a + 1 + e) ** 2


def test_bound():
    assert t.read() == data
    err = 69 * (F(101, 10**10) + F(159, t.m.Q))
    assert err + err**2 + F(2, t.m.Q) < F(e, grid)
    for name in "NP":
        for j, row in enumerate(data[name]):
            start = base[name][j]
            for k, (a, b) in enumerate(zip(start["amplitude"], row["no"], strict=True)):
                n, u = limits(b)
                branches = dict(row["first_yes"])
                rates = [
                    limits(branches[i][k] if i in branches else (0, 0))
                    for i in range(1, len(start["vacancy"]) - 1)
                ]
                low, high = map(sum, zip(*rates, strict=True))
                if j == 0:
                    assert n > 10**9 and low > 17 * 10**10 and 9 * low > u
                    if (name, k) in (("N", 35), ("P", 10)):
                        dot = sum(x * y for x, y in zip(a, b, strict=True))
                        bound = F(dot, t.m.Q**2)
                        bound += F(e * (isqrt(limits(a)[1]) + isqrt(u) - e), grid**2)
                        assert bound < -F(25, 10**7)
                    if name == "N" and k == 10:
                        assert 2000 * u < low
                    if name == "N" and k == 17:
                        assert n > 8 * high
                elif name == "P" and k == 30:
                    assert low > 7 * u and n > 6 * 10**9


@pytest.mark.parametrize("name", ["N", "P"])
def test_native(name):
    f = t.f
    layout = f.guide(name)
    w = layout[0]
    g = f.a.c.Positive(layout)
    edge, _, tail, triple = f.a.cuts.masks(w)
    even = np.eye(5)
    for j in (0, 2, 4):
        even = even @ (np.eye(5) + g.signs[j]) / 2
    ray = np.linalg.eigh(even)[1][:, -1]
    det = np.outer(g.det, g.det)
    steps = [g.layer(row) for row in f.s.LAYERS]
    for side, h in enumerate((9, 0)):
        row = data[name][side]
        probe = [10, 17, 35] if h else [22, 30]
        initial = t.m.words(w, h)[probe]
        final = t.m.words(w, 9 - h)[probe]
        n = len(t.m.track(h)) - 1
        for gap in [True, False] if h else [True]:
            x = np.zeros((len(w), 5, len(probe)), complex)
            x[initial] = ray[:, None] * np.eye(len(probe))[:, None, :]
            y = np.zeros_like(x)
            y[final] = x[initial]
            back = [y]
            for j in range(n - 1, 0, -1):
                back.append(
                    (
                        steps[(2 + j) % 4].conj().T @ back[-1].reshape(-1, len(probe))
                    ).reshape(x.shape)
                )
            parts = []
            for j in range(1, n):
                turn = (steps[(j + 1) % 4] @ x.reshape(-1, len(probe))).reshape(x.shape)
                x = turn.copy()
                if gap:
                    x[tail] = 0
                    x[triple] -= det @ x[triple]
                else:
                    x[~edge] = 0
                    x -= det @ x
                z = np.einsum("xij,xij->j", back[-j].conj(), turn - x)
                parts.append(z)
                if gap and h:
                    assert max(abs(z)) < 1e-13
                else:
                    target = dict(row["first_yes"]).get(j, [[0, 0]] * 36)
                    assert (
                        max(
                            abs(
                                z
                                - np.array([complex(*target[i]) for i in probe]) / t.m.Q
                            )
                        )
                        < e / grid
                    )
            safe = np.einsum("xij,xij->j", back[1].conj(), x)
            full = safe + sum(parts)
            free = (
                np.array([complex(*base[name][side]["amplitude"][i]) for i in probe])
                / t.m.Q
            )
            assert max(abs(free - full)) < e / grid
            if gap and h:
                assert max(abs(safe - full)) < 1e-13
            else:
                assert (
                    max(
                        abs(
                            safe
                            - np.array([complex(*row["no"][i]) for i in probe]) / t.m.Q
                        )
                    )
                    < e / grid
                )
