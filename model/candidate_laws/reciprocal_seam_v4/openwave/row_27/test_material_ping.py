"""Independent full-generator replay and a comparison with unprobed lower surveys."""

from collections import Counter
from itertools import pairwise
import json

import numpy as np
from scipy.linalg import expm

from . import material_ping as m
from ...runner import check

SAVED = json.loads(m.OUT.read_text())


def close(a, b):
    np.testing.assert_allclose(a, b, rtol=0, atol=3e-13)


def test_balance_and_replay():
    check(m.report(), SAVED)
    assert SAVED["priority"] == [[14, 23, 22, 26, 25, 33, 31, 32, 29, 30], [14, 18, 17]]
    for mark in [2, 3]:
        s, x, _ = m.guide(mark)
        assert [{s.edges[k] for k in row} for row in s.layers] == [
            set(list(pairwise(m.E))[i::2]) for i in (0, 1)
        ]
        for pos, flow in zip(x, s.fluxes, strict=True):
            charge = Counter()
            for a, b, f in SAVED["exterior"] + [
                [*e, n] for e, n in zip(s.edges, flow, strict=True)
            ]:
                assert m.wiring()[a, b] == m.wiring()[b, a] > 0
                charge[a] += f
                charge[b] -= f
            assert {a: n for a, n in charge.items() if n} == dict.fromkeys(
                m.E + m.D, 1
            ) | m.PARKED | {m.E[pos]: -3}
            assert all(
                f == (2 if m.E.index(e[0]) < pos else -2)
                for e, f in zip(s.edges, flow, strict=True)
            )


def test_native_timing():
    p = SAVED["edge_probability"]
    s, x, y = m.guide()
    a, b = [expm(-1j * s._generator(row)) for row in s.layers]
    for row in SAVED["centred"] + [SAVED["moved"], SAVED["dark"], SAVED["bright"]]:
        o, base = row["origin"], row["lower"]
        v = a @ (
            np.sqrt(p / 2)
            * np.isin(y, [o - 1, o])
            * ((x == base) + complex(*row["phase"]) * (x == base + 1))
        )
        for z in row["visits"]:
            h = z["h"]
            # A new terminal copy at every h. The unprobed right slot
            # probability averages all source placements in the occupied branch.
            pred = np.linalg.norm(v[x == o + h]) ** 2 / (2 * p)
            v = (a if h % 2 == 0 else b) @ v
            paired = v * ((y == o + h - 1) & (x == o + h))
            close(z["meeting"], np.linalg.norm(paired) ** 2)
            for i in range(1, h):
                paired = (a if (h + i) % 2 == 0 else b) @ paired
                if i < h - 1:
                    close(paired[y == o], 0)
            close(z["paired_return"], np.linalg.norm(paired[y == o]) ** 2)
            close(z["direct"], p / 2**h)
            close(z["any_return"], p / 2 ** (2 * h - 1))
            close(z["paired_return"] / z["any_return"], pred)
    for a, b in zip(
        SAVED["centred"][-1]["visits"], SAVED["relabel"]["visits"], strict=True
    ):
        for key in a:
            close(a[key], b[key])


def test_distance_and_dark_control():
    def first(row):
        return next(z for z in row["visits"] if z["paired_return"] > 1e-5)

    for d, row in enumerate(SAVED["centred"], 1):
        z = first(row)
        assert z["home"] == 2 * d - 1
        close(z["paired_return"], SAVED["edge_probability"] * 2 ** (1 - 3 * d))
    assert first(SAVED["moved"])["home"] == 5
    dark = first(SAVED["dark"])
    assert dark["home"] == first(SAVED["bright"])["home"] == 7
    close(dark["paired_return"], first(SAVED["bright"])["paired_return"])
    assert dark["paired_return"] > 2e-5


def test_unprobed_occupancy_on_every_lower_column():
    # All other letters 1. Each column is a distinct initial position of 5.
    s, x, y = m.guide(3)
    u = m.Sector(s.edges, dict.fromkeys(m.E, 1) | {m.E[0]: 5}, [-2] * len(s.edges))
    address = np.array([m.E.index(u.owners[w.index(5)]) for w in u.words])
    plain = np.eye(len(m.E))[address]
    home = 1
    marked = (x[:, None] == np.arange(len(m.E))) * (y[:, None] == home)
    for h in range(1, 10):
        marked = m.run(s, marked, h, 1)
        found = marked * ((x == home + h) & (y == home + h - 1))[:, None]
        returned = m.run(s, found, h + 1, h - 1)[y == home]
        independent = plain[address == home + h]
        # A fair 1/2 choice of the colour relabelled as 3.
        close(
            2 ** (2 * h - 1) * (returned.conj().T @ returned),
            independent.conj().T @ independent,
        )
        plain = expm(-1j * u._generator(u.layers[h % 2])) @ plain
