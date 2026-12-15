"""Independent checks of sector overlaps, contact times and the observed parity loss."""

from fractions import Fraction as Q
from itertools import combinations, permutations
import json

import numpy as np

from . import rank_meeting as r
from . import three_returns


def test_six_colour_sector():
    # Span by products of alternating triples. Project to even pairs without
    # invoking the five-dimensional matrices used by the flight.
    words = sorted(set(permutations((1, 1, 2, 2, 3, 3))))

    def sign(t):
        a, b, c = t
        return (b - a) * (c - b) * (c - a) // 2

    det = np.array(
        [
            [
                sign([w[i] for i in g]) * sign([w[i] for i in range(6) if i not in g])
                for g in combinations(range(6), 3)
            ]
            for w in words
        ]
    )
    swaps = [
        np.array([words.index(w[:i] + w[i : i + 2][::-1] + w[i + 2 :]) for w in words])
        for i in range(5)
    ]
    for i in (0, 2, 4):
        det = det + det[swaps[i]]
    v = det[:, np.argmax(np.max(abs(det), axis=0))]
    j = np.argmax(abs(v))
    assert v[j] and np.array_equal(v[j] * det, np.outer(v, det[j]))
    for i in (1, 3):
        assert 2 * v @ v[swaps[i]] == -(v @ v)
    assert 4 * v @ v[swaps[1]][swaps[3]] == v @ v


def test_forced_transfer_and_pivot():
    # Enumerate directly by positive locations, sign-free orders and vacuum.
    for side in r.LEVELS:
        n = side == "N"
        labels = (5, 4, 5) if n else (4, 4, 5)
        words = set()
        for holes in range(10):
            for weak in combinations(range(10), 3):
                if holes in weak:
                    continue
                row = [int(i != holes) for i in range(10)]
                for i, q in zip(weak, labels, strict=True):
                    row[i] = q
                groups = [int((i - (i > holes)) // 3) for i in weak]
                flux = np.cumsum([{0: 0, 1: 1, 4: 0, 5: -3}[j] for j in row]) - 3 * (
                    not n
                )
                # The price subtraction stops before sites 444 and 445.
                if groups == [0, 1, 2] and flux @ flux + 18 * (not n) in r.LEVELS[side]:
                    words.add(tuple(row))
        assert set(r.layouts(side)) == words
        assert r.forced(side) == ([14, 6, 4] if n else [2, 4, 0])
        # One N word. On P take a coherent inverse at link 452 to expose
        # only the possible crossing at 447. Both inputs belong to G30.
        w = tuple(map(int, "0115141511" if n else "1141415110"))
        assert w in words and r.meet(w, r.AB[0]) == 0
        assert r.meet(w, r.AB[1]) == 0
        if not n:
            assert w[:6] + w[6:8][::-1] + w[8:] in words
        k = 6 if n else 2
        assert r.meet(w[:k] + w[k : k + 2][::-1] + w[k + 2 :], r.AB[1]) == 1
        assert 3 * r.transfer(8 if n else 1) / 8 > (0.18741053 if n else 0.18749860)


def test_time_window_and_cost():
    data, slots = three_returns.chart()
    assert len(slots) == 455 and set(slots) == set(range(1, 8))
    assert not np.any(slots[1:] == slots[:-1])
    assert data["holders"][-10:] == json.loads(r.OUT.read_text())["holders"]
    # Each time cut equals the earlier post-visit or the later pre-visit
    # marginal at the right link. Check the change of sites between them.
    for cut in range(7):
        for left, right in set(zip(slots[:-1], slots[1:], strict=True)):
            last = cut - (cut - right) % 7
            visit = last if last > cut - (cut - left) % 7 else last + 7
            between = (
                range(visit + 1, cut + 1) if visit <= cut else range(cut + 1, visit)
            )
            assert not any((t - left) % 7 == 0 for t in between)
            assert cut - 7 <= visit - 1 < visit <= cut + 7
    # Remove the interacting pair and allow every order of the prefix.
    for lowers in (1, 2):
        for a, b in ((1, -3), (1, 0), (-3, 0), (0, 0)):
            for i in range(7 - (a == 1)):
                for j in range(lowers + 1 - (a == -3 or b == -3)):
                    e = i - 3 * j + 3 * lowers - 6
                    assert abs((e + a) ** 2 - (e + b) ** 2) <= 32
    g2 = (Q(22, 7) / 4) ** 2
    assert (Q(314, 400) * (1 - (g2 + Q(32, 216) ** 2) / 6)) ** 2 > Q(49, 100)
    assert (1 + Q(5, 7)) ** 2 < 6 * Q(49, 100)
    assert Q(51, 100) < Q(5, 7) ** 2
    assert r.denominator(1) == 1
    assert r.denominator(5) == 1865
    for w in (448, 451):
        assert r.denominator(w) == sum((6**j - 1) // 5 for j in range(1, w + 1))


def test_unread_launch():
    actual = r.report()
    saved = json.loads(r.OUT.read_text())
    assert actual.keys() == saved.keys()
    for key in ("scale", "holders", "denominator_digits"):
        assert actual[key] == saved[key]
    for side, lb in (("N", 0.0969), ("P", 0.0982)):
        for key in ("layouts_by_witness", "tagged_min_B_loss"):
            assert actual[side][key] == saved[side][key]
        # Only the three launch probes depend on the numerical eigenvectors.
        # rank_meeting.md allows 1e-8 per rate, including rounding.
        for key in ("free", "launch_yes", "launch_no"):
            np.testing.assert_allclose(
                actual[side][key], saved[side][key], atol=r.SCALE * 1e-8, rtol=0
            )
        for arm in (actual[side], saved[side]):
            raw = np.array(arm["free"]) - arm["launch_yes"] - arm["launch_no"]
            a, b, x, y = raw / r.SCALE
            mid = (a + b) / 2
            lower = mid - np.linalg.norm([a - mid, x - mid, y - mid])
            assert lower > lb + 4e-5 + 12e-8
