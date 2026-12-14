"""Independent four-site scattering check and all-input margins."""

from fractions import Fraction as F
from itertools import permutations
import json

import numpy as np
from scipy.linalg import expm

from . import open_tail as t


def test_shortest_upper():
    # Solve just the left four slots directly using local joint generators.
    # C=1, U=4. At B of count two before exchange 12, condition on U at 3.
    words = sorted(set(permutations((0, 0, 1, 4))))
    w = np.array(words)
    eye = np.eye(len(w))
    moves = []
    for j in range(3):
        swapped = w.copy()
        swapped[:, [j, j + 1]] = w[:, [j + 1, j]]
        moves.append(eye[[words.index(tuple(v)) for v in swapped]])
    start = eye[words.index((0, 0, 1, 4))]
    for e in (0, -3):
        cuts = e + np.cumsum(w == 1, axis=1)
        z = np.hypot(np.pi / 4, (2 * e + 1) / 216)
        p = (np.pi / 4 * np.sin(z) / z) ** 2
        for blocked in (None, 3):
            x = start
            for count in range(2, 10):
                h = np.diag((cuts**2).sum(1) / 108)
                if count % 4 and count != blocked:
                    h += np.pi / 4 * (eye - moves[count % 4 - 1])
                x = expm(-1j * h) @ x
                if count < 9:
                    assert np.linalg.norm(x[w[:, 0] == 4]) < 1e-13
            for other, expected in [(0, p * (1 - p * p) / 4), (1, p**3 / 4)]:
                hit = np.linalg.norm(x[(w[:, 0] == 4) & (w[:, 1] == other)]) ** 2
                assert abs(hit - (expected if not blocked else 0)) < 1e-13


def test_probes():
    receipt = json.loads(t.OUT.read_bytes())
    assert receipt == t.run()
    for side, floors in [
        ("N", [4700, 294000, 1350, 70]),
        ("P", [11700, 161000, 3400, 760]),
    ]:
        r = receipt[side]
        for key, micros in zip(
            ["free_gap_five", "launch", "escape", "same"], floors, strict=True
        ):
            a, b, x, y = [F(j, t.UNIT) for j in r[key]]
            mid = (a + b) / 2
            lo = F(micros + 80, 10**6)
            assert (
                a > lo
                and b > lo
                and (a - lo) * (b - lo) > (x - mid) ** 2 + (y - mid) ** 2
            )
        for p, q in zip(r["free_gap_five"], r["opening_odd"], strict=True):
            assert abs(4 * p - (1 + (side == "P")) * (t.UNIT - 2 * q)) <= 4
