"""Independent gate, clock, aperture and optical checks."""

import json
from itertools import combinations, product
from math import atanh, exp, sin

import numpy as np
from scipy.linalg import expm

from . import bins as b


def test_full_release():
    e = b.e
    Q = e.PLUS
    order = [j for j in b.SCHEDULE if j not in b.PASSIVE]
    sec = e.s.dynamics.Sector(
        [(j, j + 1) for j in order],
        {i: 4 if i == 8 else int(i in Q) for i in e.ALL},
        [4 * int(i == 9) for i in order],
    )
    table = b.gates({j: 4 * int(j == 9) for j in order})
    assert len(sec.words) == e.WIDTH == 280
    ix = np.array(
        [
            e.INDEX[w.index(4) + 3, tuple(i + 3 for i, t in enumerate(w) if t == 1)]
            for w in sec.words
        ]
    )
    # Exponentiate the full, simultaneous layer. Include the idle electric phase.
    for layer in sec.layers:
        U = expm(-1j * sec._generator(layer))
        P = np.eye(len(sec.words))[ix]
        for j in layer:
            P = b.act(table[order[j]], P)
        assert abs(P[:, ix] - abs(U.T) ** 2).max() < 2e-13


def test_word_counts_and_inverse():
    for a, x, c in combinations(range(9), 3):
        u, v = x - a, c - x
        for s, t in ((u, v), (v, u)):
            n = 0
            for signs in product((-1, 1), repeat=s + 2):
                pos = s
                for j, q in enumerate(signs, 1):
                    pos += q
                    if pos in (0, s + t):
                        n += pos == 0 and j == s + 2
                        break
            assert n == s - int(t == 1)
        opts = b.candidates((u - int(v == 1), v - int(u == 1)))
        assert (u, v) in opts
        assert (len(opts) == 2) == (u + v == 3)


def test_reproduction_and_missing_clocks():
    data = b.run()
    receipt = json.loads((b.HERE / "readings.json").read_text())
    assert json.loads(json.dumps(data)) == receipt
    assert data["local_ambiguities"] == 6
    assert sum(len(r["cuts"]) for r in data["results"].values()) == 44
    assert data["max_ratio_shift"] < 0.00075
    assert data["panel"] == {3: [1, 2, 3, 4, 5], 9: [5, 4, 3, 2, 1]}
    # Erasing idle receiver appointments collapses both reports into the first bin.
    assert b.candidates((0, 0)) == [(1, 1)]
    both = data["results"][5]["cuts"]["2-10"]
    assert both["predicted"] == (3, 5)
    assert [w["receiver_first_index"] for w in both["detectors"]] == [2, 3]


def test_charged_passive_observations():
    p = lambda jump: b.e.rate(jump)[0] / b.e.DEN

    def passive(table, x):
        v, w = b.qualify(table, x)
        assert abs(w - p(1) / 2) < 1e-14
        return b.record(table, v, x, 2, 10)[int(x == 9)]["first"][0]

    fields = {j: 4 * int(j == 9) for j in range(3, 10)}
    full = b.gates(fields)
    ignored = b.gates(dict.fromkeys(fields, 0))
    assert abs(passive(full, 3) - p(1)) < 1e-13
    assert abs(passive(full, 9) - p(9)) < 1e-13
    assert abs(passive(ignored, 9) - p(1)) < 1e-13
    assert passive(ignored, 9) - passive(full, 9) > 0.00029


def test_sample_guarantee():
    eta = float(b.ETA)
    assert 176 * 2 * exp(-(2**26) * ((1 - eta) / 2) ** 9 * 0.027**2 / 3) < 1e-11
    assert (7 + 0.069) * (1 + 0.027) / (1 - 0.027) - 7 < 0.5
    assert 88 * exp(-(2**19) * ((1 - eta) / 2) ** 14) < 2e-12
    assert 4 * exp(-2 * 2**29 * 0.00014**2) < 4e-9


def test_unknown_delay_control():
    for a in (0.1, 0.2, 0.3):

        def f(t, a=a):
            return atanh(sin(t * a)) / a

        result = b.optical(a)
        q = 3 / (2 + result["outer_over_inner"]) / f(1)
        assert (
            abs(max(abs(q * f(y) - y) for y in range(-2, 3)) - result["min_error"])
            < 1e-14
        )
        for center in (-0.8, -0.2, 0.3, 0.5):
            wide = f(2 - center) - f(-2 - center)
            narrow = f(1 - center) - f(-1 - center)
            assert wide / narrow > 1 + result["outer_over_inner"]
