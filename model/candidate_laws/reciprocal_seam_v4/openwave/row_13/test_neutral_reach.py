"""Independent schedule, packet transport, detector and first-opening bounds."""

from fractions import Fraction
from hashlib import sha256
import json
from math import hypot, pi, sin, sqrt

import numpy as np
from scipy.linalg import expm

from ...dynamics import Sector
from . import neutral_reach as n

DATA = json.loads(n.OUT.read_bytes())


def test_path_and_cones():
    for path in [n.f.OUT, n.pair.N_PHASE, n.pair.P_PHASE]:
        assert sha256(path.read_bytes()).hexdigest() == DATA["inputs"][path.name]
    holders, slots = n.chart()
    assert DATA["packets"] == n.packets(holders, slots)
    assert DATA["borders"] == [list(b) for b in n.BORDERS]
    # Spread all possible initial addresses, updating each matching at once.
    for (left, right), end, pre in zip(n.BORDERS, [455, 35], [71, 35], strict=True):
        u = set(range(left + 1, right + 1))
        core = set(range(446, 456))
        for step in range(1, end + 2):
            layer = np.flatnonzero(slots == (step - 1) % 7 + 1)
            for group in (u, core):
                for k in layer:
                    if k in group or k + 1 in group:
                        group.update([k, k + 1])
            assert (0 not in u) == (step <= pre or end == 35)
            assert (min(core) - max(u) > 1) == (step <= end)
            if step == 7:
                assert min(core) == 445 and (min(u), max(u)) == (left, right + 1)
            if step == 71:
                assert min(core) - max(u) - 1 == 233


def prepare(left, right, slots):
    # A controlled reflection on adjacent whole A blocks at a time.
    basis = np.eye(446)
    blocks = []
    j = 445
    while j > left:
        size = 2 if j and slots[j - 1] == 1 else 1
        blocks.append(np.sum(basis[j + 1 - size : j + 1], axis=0) / sqrt(size))
        j -= size
    assert j == left and np.array_equal(blocks[0], basis[445])
    x = blocks[0].copy()
    for a, b in zip(blocks, blocks[1:]):
        region = np.flatnonzero(a + b)
        assert len(region) <= 4 and max(region) - min(region) == len(region) - 1
        i = min(np.flatnonzero(a))
        keep = (
            sqrt(np.count_nonzero(a) / (i - left + np.count_nonzero(a) - 1))
            if i <= right
            else 0
        )
        change = a - (keep * a + sqrt(1 - keep**2) * b)
        change /= np.linalg.norm(change)
        x -= 2 * (x @ change) * change
    expected = np.zeros(446)
    expected[left + 1 : right + 1] = 1 / sqrt(right - left)
    np.testing.assert_allclose(x, expected, rtol=0, atol=5e-14)
    return expected


def test_native_packet_and_controls():
    _, slots = n.chart()
    # Native vacancy/upper exchange. A common electric wait drops out.
    sector = Sector([(0, 1)], {0: 4, 1: 0}, [0])
    assert sector.words == ((4, 0), (0, 4))
    h = sector._generator([0])
    turn = expm(-1j * h)
    fields = []
    for (left, right), trial in zip(n.BORDERS, DATA["packets"], strict=True):
        x = prepare(left, right, slots)
        flip = x * (-1) ** np.arange(len(x))
        assert np.array_equal(x * x, flip * flip)
        assert trial["maximum"] == "2"
        for j in range(35):
            layer = np.flatnonzero(slots[:445] == 1 + j % 7)
            ab = np.vstack((x[layer], x[layer + 1]))
            if j == 0:
                odd = flip[layer] - flip[layer + 1]
                assert pi / 4 * (odd @ odd) > 0.79
                assert np.isclose(odd @ odd, 4 * trial["internal_A"] / 157)
            np.testing.assert_allclose(
                np.vdot(ab, h @ ab),
                pi / 4 / 157 * float(Fraction(trial["first_35"][j])),
                rtol=0,
                atol=2e-14,
            )
            if j < 7:
                np.testing.assert_allclose(
                    np.vdot(ab, h @ ab), pi / 314 if j == 2 else 0, rtol=0, atol=1e-14
                )
            x = x.astype(complex)
            x[layer], x[layer + 1] = turn @ ab
            if j == 6:
                assert np.isclose(np.linalg.norm(x), 1)
                assert not x[:left].any() and not x[right + 2 :].any()
                np.testing.assert_allclose(
                    abs(x[[left, right + 1]]) ** 2, 1 / 314, atol=1e-14, rtol=0
                )
        # Replace the exported upper by a lower, with its compensating
        # replacement in a fixed core. Compare the common prefix of 445 links.
        q = np.zeros((157, 446), int)
        q[np.arange(157), np.arange(left + 1, right + 1)] = -3
        fields.append(
            [np.sum((np.cumsum(q, axis=1)[:, :445] + base) ** 2) for base in (0, -3)]
        )
    far, near = DATA["packets"]
    difference = [
        Fraction(a) - Fraction(b)
        for a, b in zip(far["first_35"], near["first_35"], strict=True)
    ]
    assert difference[:7] == [0] * 7
    assert (
        difference[7:9]
        == [min(difference), max(difference)]
        == [Fraction(-1, 2), Fraction(1, 4)]
    )
    np.testing.assert_array_equal(np.subtract(*fields), 157 * 108 * np.array([21, 63]))


def low(a, b, x, y):
    mid = (a + b) * 0.5
    return mid - hypot((a - b) * 0.5, x - mid, y - mid)


def price(rows):
    return (
        np.array(
            [
                np.array(r["electric"])
                + pi / 2 * sum(np.array(v) for v in r["odd"].values())
                for r in rows
            ]
        )
        / DATA["unit"]
    )


def test_prices():
    assert 2 * 167 * sin(pi / 262144) ** 2 < 5e-8
    err = 8 * 0.00012 + 5e-8
    for side, margin, m in [("N", 0.004, 1), ("P", 0.006, 2)]:
        free = price(DATA[side]["free"])
        export = price(DATA[side]["export"])
        np.testing.assert_allclose(free[:2], export[:2], rtol=0, atol=2e-11)
        # Check the saving at C from the old two-hop arrival probabilities.
        old = json.loads(n.f.open_tail.OUT.read_bytes())
        upper = 4 * np.array(old[side]["free_gap_five"]) / old["unit"]
        np.testing.assert_allclose(
            free[2] - export[2], pi / 4 * upper / m, atol=3e-11, rtol=0
        )
        export[2] += pi / 314
        assert min(low(*(free[2] - r)) for r in export) > margin + err
        assert min(low(*(free[2] - r)) for r in free[[0, 1, 3, 4]]) > 0.007
        # The comparison is a peak, not a decrease at every stop.
        if side == "P":
            assert low(*(export[-1] - free[-1])) > 0.00039
