"""Prove the pair-selection criterion by an exact four-site calculation."""

from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
import json
from math import comb, prod

import numpy as np
import sympy as sp

from . import pointer_stress as r

PAIRS = list(combinations(range(4), 2))


@lru_cache(maxsize=None)
def reference(x, y):
    # The turn only compares permutations of x. All ray phases then cancel.
    total = F(int(x == y), 3**4) * 27
    for size, n in enumerate((3, 8, 9), 1):
        for support in combinations(range(3), size):
            p = [
                F(int(a in support and b in support), size)
                for a, b in zip(x, y, strict=True)
            ]
            upper = prod(
                (int(a == b) - proj) / 2 for a, b, proj in zip(x, y, p, strict=True)
            )
            total += F(n, 20 * comb(3, size)) * (14 * prod(p) + 32 * upper)
    return total / 73


def local_exchange(x, mask):
    a, b, c, d = x
    return ((b, a) if mask & 1 else (a, b)) + ((d, c) if mask & 2 else (c, d))


def test_two_native_turns():
    # Expand odd on 12 after the disjoint native 01 and 23 turns.
    coeff = dict.fromkeys(PAIRS, F(0))
    for x in product(range(3), repeat=4):
        for left, right in product(range(4), repeat=2):
            sign = (1, 0, -1, 0)[(left.bit_count() - right.bit_count()) % 4]
            if not sign:
                continue
            a, b, c, d = local_exchange(x, left)
            y = local_exchange((a, c, b, d), right)
            value = -sign * reference(x, y) / 8
            for i, j in PAIRS:
                k, ell = x[i] - y[i], x[j] - y[j]
                coeff[i, j] += value * (
                    int((k - ell) % 3 == 0) - int((k + ell) % 3 == 0)
                )
    assert [c * 2920 for c in coeff.values()] == [0, 39, 71, 71, 39, 0]

    # A single native visit suffices. Test all cross-pair convex combinations.
    pairs = r.s.PAIRS
    H = 2 * sp.eye(15)
    for layer in (r.s.wall.A, r.s.wall.B):
        mate = {j + t: j + 1 - t for j in layer for t in (0, 1)}
        C = sp.zeros(15)
        for k, (i, j) in enumerate(pairs):
            a, b = mate.get(i, i), mate.get(j, j)
            if i == b or (a == i and b == j):
                terms = [(i, j, 220)]
            elif i == a or j == b:
                terms = [(i, j, 110), (a, b, 110)]
            else:
                terms = [(i, j, 71), (a, b, 71), (a, j, 39), (i, b, 39)]
            for x, y, w in terms:
                C[k, pairs.index(tuple(sorted((x, y))))] = sp.Rational(w, 220)
        assert C == C.T and C * sp.ones(15, 1) == sp.ones(15, 1)
        H -= C
    mean = sp.ones(15) / 15
    inverse = (H + mean).inv() - mean
    assert inverse * H == sp.eye(15) - mean
    assert max(sum(abs(a) for a in inverse.row(k)) for k in range(15)) < 12


def test_profile_and_two_origins():
    data = json.loads(r.OUT.read_bytes())
    assert data == r.report()
    h = 11 / 146 / 15
    # The adjacent and remote selector counts independently fix every absolute rate.
    for arm, k in (("sum", 8), ("difference", 9)):
        p = 17 / 73 + k * h
        source = data["arms"][arm]
        for label, start, wall in (("A", 1, 0), ("B", 0, 2)):
            record = source[label]
            assert record["matches"] == record["after"]
            np.testing.assert_allclose(
                1 - 2 * np.array(record["matches"]) / r.UNIT, p, atol=2e-10, rtol=0
            )
            assert not any(record["current"])
            assert record["score"] == r.pack(p * np.array([2, 3, 3, 3, 3, 2]))
            active = np.arange(5) % 2 == start
            assert record["force"] == r.pack(
                p * np.r_[wall, np.where(active, -2, 4), wall]
            )
            assert record["stress"] == r.pack(
                p * np.array([2 - wall, 1, 1, 1, 1, 2 - wall])
            )
            assert source["collision_at_290"][label] == r.pack(
                [(1 - p) / 2, p, p, 3 * p, p]
            )
    d, s = [data["arms"][a] for a in ("difference", "sum")]
    np.testing.assert_allclose(
        (np.array(d["phase_control"]) - s["phase_control"]) / r.UNIT,
        -h / 2,
        rtol=0,
        atol=1e-10,
    )
    # Delayed all-attempts results on all 15 pairs, before any pooling.
    trials = json.loads(r.s.OUT.read_bytes())["trials"]
    hq = (
        np.mean(
            [
                row["difference"]["total_score"] - row["sum"]["total_score"]
                for row in trials
            ]
        )
        / r.s.UNIT
    )
    assert abs(hq - 16 * h) < 1e-9
