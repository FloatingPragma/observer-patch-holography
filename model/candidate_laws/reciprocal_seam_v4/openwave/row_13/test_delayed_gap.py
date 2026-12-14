"""Check the reduced corridor against native gates with the inward contacts live."""

from itertools import permutations
import json
from math import hypot, sqrt

import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import expm_multiply

from ...dynamics import CHARGE_THIRDS, RATE, Sector
from . import delayed_gap as a

DATA = json.loads(a.OUT.read_bytes())
ROUTE = json.loads(a.f.OUT.read_bytes())


def extrema(p):
    x, y, u, v = p
    m = (x + y) / 2
    r = hypot(x - m, u - m, v - m)
    return m - r, m + r


def error(p):
    norm = sqrt(extrema(p)[1] + 4e-8)
    return 4e-8 + 2e-5 * norm + 1e-10


def test_floors_and_receipt():
    assert DATA == a.read()
    floors = {
        "N": [(2837, 1838, 850), (1875, 1294, 503), (31, 26, 3), (17, 15, 1)],
        "P": [(5593, 3501, 1738), (3780, 2542, 1053), (70, 60, 9), (40, 34, 4)],
    }
    for side in "NP":
        for (d, gain), (free, miss, diff) in zip(
            [(6, 7), (7, 9), (15, 39), (16, 40)], floors[side], strict=True
        ):
            r = DATA[side][str(d)]
            e, q, y, n = [
                np.array(r[k]) / a.UNIT
                for k in ("first", "free", "early_yes", "early_no")
            ]
            assert extrema(q)[0] - error(q) > free / 1e6
            assert extrema(n)[0] - error(n) > miss / 1e6
            assert extrema(q - n - y)[0] - sum(map(error, [q, n, y])) > diff / 1e6
            assert extrema(q - gain * e)[0] > error(q) + gain * error(e)


def test_vacant_second_place_and_large_distance_bound():
    alpha, beta = (1 - 1j) / 2, (1 + 1j) / 2
    for d in (6, 7, 15, 16):
        x = a.channel(d, "N", 0, *a.schedule(ROUTE, d))
        np.testing.assert_allclose(
            x["free"] / beta**d, [[alpha + d * alpha**2, beta]], atol=1e-12, rtol=0
        )
    r = abs(beta)
    assert (1 + r) * r / (1 - r) + r / sqrt(0.0188) < 9.4
    bound = (0.8**409) * (8**36)
    assert bound < 1e-6
    assert (hypot(1, 447) / 2 * sqrt(1 - bound) - 9.4) ** 2 > 45000


def test_suffix_trace_against_native_holders():
    # Four initial places including a vacancy. All permutations and their
    # coherences. The two further inward contacts stay live.
    d = 7
    layers, first = a.schedule(ROUTE, d)
    priority = ROUTE["priorities"][-d - 9 :]
    order = sorted(range(d + 3), key=priority.__getitem__)
    edges = [(j, j + 1) for j in order]
    for side, body in [("N", (4, 0, 1, 5)), ("P", (4, 0, 4, 1))]:
        words = [(0,) * d + w for w in sorted(set(permutations(body)))]
        cuts = np.cumsum([CHARGE_THIRDS[k] for k in words[0]]) - 3 * (side == "P")
        s = Sector(edges, dict(enumerate(words[0])), cuts[order])
        assert len(s.layers) == len(layers)
        w = np.array(s.words)
        eye = diags(np.ones(len(w)), format="csr")
        gates = [
            -1j * (diags(s.electric) + RATE * sum(eye - eye[s.swaps[j]] for j in links))
            for links in s.layers
        ]
        x = np.zeros((len(w), len(words)), complex)
        x[[s.words.index(word) for word in words], np.arange(len(words))] = 1
        for k in range(first + len(layers)):
            if k == first:
                yes = (w[:, 0] == 4)[:, None]
                x = np.column_stack((x, x * yes, x * ~yes))
            x = expm_multiply(gates[k % len(gates)], x)
            if k == 1:
                prefix = x.copy()
        terminal = x[(w[:, 0] == 4) & (w[:, 1:4] == 0).all(1)]
        reduced = np.zeros((3, len(words), len(words)), complex)
        for other in sorted(set(body)):
            if other == 4 and side == "N":
                continue
            idx = [
                i
                for i in range(len(w))
                if tuple(w[i, : d + 2]) == (0,) * d + (4, other)
            ]
            rows = [idx]
            if other != 4:
                rows.append(
                    [
                        s.words.index((0,) * d + (other, 4) + s.words[i][-2:])
                        for i in idx
                    ]
                )
            initial = prefix[rows]
            q = a.channel(d, side, other, layers, first)
            for h, name in enumerate(["free", "early_yes", "early_no"]):
                y = np.einsum("ab,bcj->acj", q[name], initial).reshape(-1, len(words))
                reduced[h] += y.conj().T @ y
        for z, h in zip(np.split(terminal, 3, axis=1), reduced, strict=True):
            np.testing.assert_allclose(z.conj().T @ z, h, atol=1e-13, rtol=0)
