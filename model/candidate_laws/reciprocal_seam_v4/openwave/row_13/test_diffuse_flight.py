"""Check the weighted contraction, apparatus control and absolute prices."""

from fractions import Fraction as Q
from itertools import product
import json
from math import prod

import numpy as np
from scipy.linalg import expm

from ...dynamics import CHARGE_THIRDS, Sector
from . import diffuse_flight as f


def test_chart_and_scalar_certificate():
    record = json.loads(f.OUT.read_text())
    assert f.calculate() == record
    _, slots = f.chart()
    assert set(slots) == set(range(1, 8))
    assert all(slots[1:] != slots[:-1])
    for row in [*record["three_ranks"], record["first_rank_through_110"]]:
        r, g = Q(row["r_hundredths"], 100), Q(row["g_millionths"], 10**6)
        assert r > g > 1 and 2 * (g - 1 / g) ** 2 >= (r - 1 / r) ** 2
        # Derive every pre-visit ratio by updating all endpoint weights.
        w = [Q(1)]
        for k in f.corrections(slots):
            w.append(w[-1] / (r * g**k))
        start = w.copy()
        for s in range(1, 8):
            for i in np.flatnonzero(slots == s):
                assert w[i] == r * w[i + 1]
                w[i] /= g
                w[i + 1] /= g
        assert w[1:-1] == [v / g**2 for v in start[1:-1]]
        assert w[0] == start[0] / g and w[-1] == start[-1] / g
        ranks, dist = (3, 2 * row["gap"] - 1) if "gap" in row else (1, 336)
        ratio = prod(start[j] / start[j - dist] for j in range(446, 446 + ranks))
        ratio *= g ** (2 * ranks * row["sweeps"])
        assert 0 <= row["upper_billionths"] - 10**9 * ratio**2 < 1


def test_native_contraction():
    order = [3, 1, 4, 0, 2]
    for incoming in (-3, 0):
        labels = [0, 5, 1, 4, 0, 0]
        field = incoming + np.cumsum(np.array(CHARGE_THIRDS)[labels])
        s = Sector([(i, i + 1) for i in order], dict(enumerate(labels)), field[order])
        pos = np.nonzero(s.words)[1].reshape(-1, 3)
        slots = np.zeros(5, int)
        for t, layer in enumerate(s.layers, 1):
            for j in layer:
                slots[order[j]] = t
        r = 1.38
        g = 1.258199
        tilt = np.cumprod([1, *(1 / (r * g**k) for k in f.corrections(slots))])
        for layer in s.layers:
            u = expm(-1j * s._generator(layer))
            old = np.cumprod(tilt[pos], axis=1)
            for j in layer:
                tilt[order[j] : order[j] + 2] /= g
            new = np.cumprod(tilt[pos], axis=1)
            for a, b in zip(old.T, new.T, strict=True):
                assert np.linalg.norm(b[:, None] * u / a, 2) < 1 + 2e-13
        # Reversing a single neutral order by a whole swap breaks the bound.
        assert r / g > 1.09


def test_preprogrammed_controls():
    _, slots = f.chart()
    for d, n, _ in f.CASES:
        for hole in range(446, 456):
            word = list(range(456))
            route = list(f.route(slots, d, hole))
            assert len(route) <= 7 * n
            for t, moves in enumerate(route):
                assert all(slots[i] == t % 7 + 1 for i in moves)
                for i in moves:
                    word[i], word[i + 1] = word[i + 1], word[i]
            live = [x for x in word if x >= 446 and x != hole]
            assert live == [x for x in range(446, 456) if x != hole]
            for j in (3, 6):
                assert word.index(live[j]) - word.index(live[j - 1]) > d


def positive(a, b, x, y):
    z = (a + b) / 2
    return min(a, b) > 0 and a * b > (x - z) ** 2 + (y - z) ** 2


def test_input_and_price():
    launch = json.loads(f.OUT.with_name("neutral_reach.json").read_bytes())
    tags = json.loads(f.OUT.with_name("tagged_open.json").read_bytes())
    for side, h, tag in (("N", 928, 372), ("P", 886, 181)):
        row = launch[side]["free"][0]
        # Uniform four-probe error and an extra 1e-7 for the pi/2 enclosure.
        hi = Q(h, 1000) - 4 * Q(12, 10**5) - Q(1, 10**7)
        assert positive(
            *[
                hi
                - (v + Q(1570796327, 10**9) * sum(w[j] for w in row["odd"].values()))
                / launch["unit"]
                for j, v in enumerate(row["electric"])
            ]
        )
        assert positive(
            *[
                Q(v, tags["scale"]) - Q(tag, 1000) - Q(61, 10**6)
                for v in tags[side]["marked_initial"]
            ]
        )
        for minority in range(3):
            values = []
            for weak in product(range(3), repeat=3):
                q = [1] * 9
                for j, i in enumerate(weak):
                    q[3 * j + i] = -3 if (j == minority) == (side == "P") else 0
                cuts = [sum(q[:j]) - (3 if side == "P" else 0) for j in range(1, 10)]
                assert cuts[-1] == 0
                values.append(
                    sum(v * v for v in cuts) + 160 * (cuts[2] ** 2 + cuts[5] ** 2)
                )
            assert (
                min(values)
                == ((812, 332, 812) if side == "N" else (3239, 812, 332))[minority]
            )
    # Reversal of P charge order with the same two gaps and the same prefix.
    _, slots = f.chart()
    assert np.flatnonzero(slots == 7).tolist() == [45]
    assert Q(126 * 9 + 332, 108) < 14 < 38 < Q(126 * 9 + 3239, 108)
