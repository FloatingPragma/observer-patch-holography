"""Reconstruct contact prices by scanning the actual charge and vacancy words."""

from fractions import Fraction as Q
from itertools import combinations, product
import json

import numpy as np

from . import electric_contact as e


def decode(side, mask, lt, rt):
    r = 4 if side == "N" else 3
    first = (1,) if side == "P" else ((8,) if lt else range(1, 8))
    last = (8,) if rt else range(1, 8)
    for low, a, b in product(combinations(range(r + 4), r - 2), first, last):
        gaps = (*mask, b) if side == "P" else (a, *mask, b)
        w = [0]
        for j, g in enumerate((*gaps, 1)):
            w.extend([-3 if j in low else 1] + [0] * (g - 1))
        w.append(0)
        cuts = np.cumsum(w) + (0 if side == "N" else -3)
        # Reject any neutral place between charges with zero field.
        if any(x == c == 0 for x, c in zip(w[2:-2], cuts[2:-2], strict=True)):
            continue
        yield tuple(w)


def test_contact_forms():
    # Treat a missing outer hop as deletion from the lower comparison.
    for side in "NP":
        for m, lt, rt, (diag, links) in e.blocks(side):
            words = list(decode(side, m, lt, rt))
            assert len(words) == len(diag)
            index = {w: i for i, w in enumerate(words)}
            u, _ = e.certify(diag, links, e.TARGET[side])
            for word, i in index.items():
                v = int(u[i])
                field = sum(
                    (sum(word[:j]) + (0 if side == "N" else -3)) ** 2
                    for j in range(2, len(word) - 1)
                )
                price = (field * e.F + (0 if side == "N" else 108 * 179000)) * v
                occupied = [j for j, x in enumerate(word) if x]
                gapindex = 4 if side == "N" else 3
                left, right = occupied[gapindex - 1 : gapindex + 1]
                touching = right == left + 1 and sum(word[:right]) == (
                    0 if side == "N" else 3
                )
                for j in range(1, len(word) - 2):
                    x, y = word[j : j + 2]
                    if x == y == 1:
                        price += (
                            2 * e.G // 3 if word[:j].count(1) == 2 else 2 * e.G
                        ) * v
                    elif x * y < 0:
                        other = word[:j] + (y, x) + word[j + 2 :]
                        price += e.G * (v - int(u[index[other]]))
                    elif (x == 0) != (y == 0):
                        if touching and j in (left - 1, right):
                            price += e.G * v
                # First and last spacings are lengths of terminal blank runs plus one.
                trim = word[1:-1]
                for first in [False, True]:
                    if first and side == "P":
                        continue
                    row = trim[::-1] if first else trim
                    far = next(j for j in range(1, len(row)) if row[-1 - j])
                    if far == 8:
                        continue
                    for step in [-1, 1]:
                        if 1 <= far + step <= 7:
                            q = row[:-far] + (0,) * (far + step - 1) + row[-1:]
                            other = (0,) + (q[::-1] if first else q) + (0,)
                            price += e.G * (v - int(u[index[other]]))
                assert price >= 108 * e.TARGET[side] * v


def test_receipt_and_control():
    assert e.report() == json.loads(e.OUT.read_bytes())
    g = Q(112199, 10**6)
    assert min(Q(9, 108) + g * Q(7, 8), Q(18, 108) + g * Q(1, 9), Q(27, 108)) > Q(
        179, 1000
    )
    c = Q(593823, 10**6) + 10 * Q(1122, 10000) * (Q(8, 55**2) + Q(4, 51**2))
    assert c < Q(59852, 10**5)
    assert Q(46, 108) > Q(405527, 10**6)
    # Two separate upper packets match both measured removal moments.
    for n in [1, 3]:
        a = np.pi * np.arange(1, 55) / 55
        v = np.sin(a) * np.sqrt(2 / 55)
        t = np.sqrt(n) / sum(v)
        z = t * v + np.sqrt(1 - t * t) * np.sin(2 * a) * np.sqrt(2 / 55)
        assert abs(sum(z) ** 2 - n) < 1e-12 and abs(z @ z - 1) < 1e-12
    for gap in [1, 4, 12]:
        old = np.array([2, 4, 8])

        def field(x):
            return sum((-3 + int((x <= j).sum())) ** 2 for j in range(30))

        assert field(old + gap) - field(old) == 9 * gap
