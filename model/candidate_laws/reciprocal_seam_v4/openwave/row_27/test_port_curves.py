"""Signed returns on both clocks and curvature controls for the extra holder."""

from fractions import Fraction as Q
from itertools import combinations, product
import json
from math import asinh, cos, cosh, pi, sin, sinh, sqrt

import numpy as np

from . import port_curves as c


def test_returns_with_sixth_station():
    saved = json.loads(c.OUT.read_bytes())
    assert saved == json.loads(json.dumps(c.report(), default=str))
    assert len(saved["extra_ports"]) == 12
    _, (bank, d, lap) = c.registration()
    d = d.astype(float)

    # Replay on the three mirror settings, relative to own launch.
    def probe(i, j):
        q = np.zeros((len(d), 3))
        p = np.repeat(bank[i, :, None], 3, axis=1).astype(float)
        log = []
        for _ in range(9):
            p -= lap @ q / 3
            q += d[:, None] * p
            p += bank[j, :, None] * ((bank[j] @ q) * [-1, 0, 1])
            log.append(bank[i] @ q)
        neg, off, pos = np.array(log).T
        return (pos - neg) / 2, (pos + neg) / 2 - off

    for item, t in zip(saved["links"], (3, 2, 2, 4, 4), strict=True):
        assert item["odd_even_writes"] == [2 * t, 2 * t + 1]
        assert Q(item["any_port_pair_floor"]) > Q(2, 10**9)
        for a, b in product(range(3), repeat=2):
            x, y = 15 + a, 3 * item["to"] + b
            k = Q(item["first_block"][a][b])
            for i, j in ((x, y), (y, x)):
                odd, even = probe(i, j)
                assert max(abs(odd[: 2 * t - 1])) < 2e-13
                assert max(abs(even[: 2 * t])) < 2e-13
                assert abs(odd[2 * t - 1] - float(k * k)) < 2e-13
                assert abs(even[2 * t] - float(k * k) * (bank[j] ** 2 @ d)) < 2e-13


def test_two_then_three_ranges():
    phi = (1 + sqrt(5)) / 2
    lo, hi = 0.614, 0.615
    assert sinh(1.5 * lo) / sinh(lo) < phi < sinh(1.5 * hi) / sinh(hi)
    # Explicit hyperbolic regular pentagon, then the extension at 2 and 4.
    for _ in range(40):
        z = (lo + hi) / 2
        if sinh(1.5 * z) / sinh(z) < phi:
            lo = z
        else:
            hi = z
    radius = asinh(sinh(z) / sin(pi / 5))

    def chord(k):
        return 2 * asinh(sinh(radius) * sin(k * pi / 5)) / z

    assert abs(chord(1) - 2) < 1e-12 and abs(chord(2) - 3) < 1e-12
    angle_cos = (cosh(2 * z) * cosh(3 * z) - cosh(4 * z)) / (sinh(2 * z) * sinh(3 * z))
    assert abs(angle_cos) < 1
    # Spherical upper bound, with all three fresh ranges allowed 0.1 error.
    assert 2 * pi / 0.73 < 1.9 + 3 + 3.9
    # Necessary Ptolemy inequality fails over the same error box.
    assert sinh(1.5 * 0.614) * sinh(1.95 * 0.614) > 1.59
    assert sinh(0.615) * (sinh(2.05 * 0.615) + sinh(1.05 * 0.615)) < 1.52
    # With two links only, all ten pairs pass weak triangle tests (H²).
    for i, j in c.s.PAIRS:
        s, t = (3, 2, 2, 4, 4)[i], (3, 2, 2, 4, 4)[j]
        gap = 2 if (j - i) in (1, 4) else 3
        assert abs(s - t) <= gap <= s + t
    assert 2 * cos(2 * 0.73) + 2 * cos(3 * 0.73) > -1


def test_all_fifteen_front_times_match_face_routing():
    # Discard signed gains and face weights. Count adjacency moves only.
    _, (bank, d, lap) = c.registration()
    fronts = c.s.fronts(bank, d, lap)
    support = np.any(bank.reshape(6, 3, -1) != 0, axis=1)
    assert support.shape == (6, 48) and np.all(support.sum(axis=1) == 3)
    adjacent = lap < 0
    early = json.loads(c.s.OUT.read_bytes())["returns"]
    new = json.loads(c.OUT.read_bytes())["links"]
    for i, j in combinations(range(6), 2):
        seen = support[i]
        for hops in range(4):
            if np.any(seen & support[j]):
                break
            seen = seen | (adjacent @ seen)
        else:
            raise AssertionError("No route within three crossings")
        t = next(
            k
            for k, row in enumerate(fronts, 1)
            if row[3 * i : 3 * i + 3, 3 * j : 3 * j + 3].any()
        )
        record = early[f"{i}{j}"] if j < 5 else new[i]
        assert t == 1 + hops
        assert record["odd_even_writes"] == [2 * t, 2 * t + 1]
