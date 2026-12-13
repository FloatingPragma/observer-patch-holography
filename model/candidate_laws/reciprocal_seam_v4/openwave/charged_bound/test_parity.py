"""Full-label cross-checks of the one-sweep and sign comparisons."""

from collections import defaultdict
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ...dynamics import Sector
from . import parity as m


def test_first_sweep():
    edges = [(0, 1), (2, 3), (4, 5), (1, 2), (3, 4)]
    service = Sector(edges, dict(enumerate([0, 1, 5, 2, 3, 0])), [0, -2, 0, 1, -1])
    full = np.eye(len(service.words), dtype=complex)
    for active in service.layers:
        full = expm(-1j * service._generator(active)) @ full
    # Every full-word one-edge move has a nonzero amplitude. Thus even
    # granting sharp colour names removes no edges from the connected graph.
    assert np.min(abs(full[service.swaps, np.arange(len(full))])) > 0.1
    groups = defaultdict(list)
    for i, w in enumerate(service.words):
        groups[tuple(m.Q[x] for x in w)].append(i)
    # Every block to each sharp charge outcome is a scalar times a unitary.
    for i in groups.values():
        for j in groups.values():
            block = full[np.ix_(i, j)]
            effect = block.conj().T @ block
            np.testing.assert_allclose(
                effect, np.eye(6) * np.trace(effect) / 6, rtol=0, atol=2e-13
            )


def test_signed_density():
    # Independently exponentiate the full 360-word first generator and
    # use the expanded D formula instead of the two sequential sign tests.
    edges = [(0, 1), (2, 3), (4, 5), (1, 2), (3, 4)]
    service = Sector(edges, dict(enumerate([0, 1, 5, 2, 3, 0])), [0, -2, 0, 1, -1])
    full = expm(-1j * service._generator(service.layers[0]))

    def read(v, parity):
        def mean(*indices):
            z = 0j
            for w, a in v.items():
                for i in reversed(indices):
                    w = m.swap(w, i)
                z += np.conj(v.get(w, 0)) * a
            return z

        d = []
        for a in range(8):
            b = a + 1
            d.append(
                (
                    3
                    - mean(a)
                    - mean(b)
                    - mean(a, b, a)
                    + (1j if a % 2 == parity else -1j) * (mean(a, b) - mean(b, a))
                ).real
            )
        return [
            sum(d[parity::2]),
            sum(d[1 - parity :: 2]),
            np.dot(np.arange(8) - 3.5, d) / sum(d),
        ]

    def pack(w):
        return (0, 0) + w + (0, 0)

    for sign in [1, -1]:
        for r in range(4):
            start = m.sharp(r, sign)
            end = full @ np.array([start.get(pack(w), 0.0) for w in service.words])
            out = {pack(w): a for w, a in zip(service.words, end, strict=True)}
            report = m.shell(r, sign)
            for i, (v, k) in enumerate(((start, "start"), (out, "after"))):
                np.testing.assert_allclose(
                    read(v, i),
                    [report[k][x] for x in ("right", "left", "center")],
                    atol=1e-12,
                    rtol=0,
                )


def test_charge():
    data = m.run()
    m.b.check(data, json.loads(Path(m.__file__).with_suffix(".json").read_bytes()))
    _, _, layers, _ = m.b.setup()
    lo, hi = data["cone"]
    for s, sign in enumerate([1, -1]):
        v = {
            (0,) * (m.START - lo - 3) + w + (0,) * (hi - m.START - 6): a
            for w, a in m.sharp(1, sign).items()
        }
        for t, layer in enumerate((layers * 2)[:9], 1):
            v = m.match(v, [x - lo for x in layer if lo <= x < hi])
            unit = guard = adjacent = 0.0
            for w, a in v.items():
                x, y, z = sorted(w.index(i) for i in (1, 2, 3))
                lower = w.index(5)
                d = max(x - lower, lower - z)
                unit += abs(a) ** 2 * (z - x < 7 and d >= 1)
                guard += abs(a) ** 2 * (z - x < 7 and d >= 2)
                adjacent += abs(a) ** 2 * (max(lower, z) - min(lower, x) == 3)
            out = data["series"][t]
            np.testing.assert_allclose(
                [unit, guard, adjacent],
                [out[k][s][1] for k in ("unit", "guarded", "adjacent")],
                atol=1e-12,
                rtol=0,
            )
    assert max(max(row["variation"]) for row in data["series"][:8]) < 1e-12
    assert min(data["series"][8]["variation"]) > 0.24
    for line in data["shell"]:
        for r, t in enumerate(line):
            start = t["start"]
            x = start["center"] + start["speed"]
            assert abs(t["exchange_only"]["center"] - x) < 1e-12
            if r in (0, 3):
                assert abs(t["after"]["center"] - x) > 0.009
                assert start["right"] - t["after"]["right"] > 0.05
    assert (
        abs(data["neutral"]["start"]["center"] - data["neutral"]["after"]["center"])
        < 1e-12
    )


def test_lower_exit():
    def crossing(k):
        w = np.hypot(m.G, k / 216)
        return (m.G * np.sin(w) / w) ** 2

    series = m.run()["series"]
    for s in (0, 1):
        for r in (1, 2):
            assert series[0]["unit"][s][r] == 0
            assert (
                abs(series[2]["unit"][s][r] - (1 - crossing(1)) * crossing(8)) < 1e-12
            )
            assert series[8]["guarded"][s][r] > 0.14
        for r in (0, 3):
            assert abs(series[1]["guarded"][s][r] - crossing(9)) < 1e-12
    assert series[9]["unit"][0][1] - series[9]["unit"][1][1] > 0.1
