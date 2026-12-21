"""Integer sub- and supersolutions for the 171 possible pre-reply placements."""

from fractions import Fraction as Q
from math import factorial, isqrt
import json
from pathlib import Path
import sys

import numpy as np

from . import echo, prepare

S = 10**12
F = 10**15
OUT = Path(__file__).with_suffix(".json")


def ready(k):
    """Enclose the ready probability for k spare halves with no float input."""
    b = 10**22
    r = isqrt(5 * b * b)
    assert r * r < 5 * b * b < (r + 1) ** 2
    x0, x1 = [(3 + Q(k, 2) - (3 + Q(t, b)) / 2) / 16 for t in (r + 1, r)]
    assert 0 < x0 < x1 < 1

    def series(x, n):
        return sum((-x) ** j / factorial(j) for j in range(n + 1))

    lo, hi = series(x1, 13), series(x0, 14)
    a = int(F * lo)
    assert Q(a, F) <= lo < hi <= Q(a + 1, F)
    return a, a + 1


def directed(h, index):
    """Each ordered transferable edge, including the absorbing moves."""
    result = []
    for y in h:
        row = []
        for i, j in prepare.graph()[0].pair.tolist():
            for a, b in ((i, j), (j, i)):
                if y[a] == 0:
                    continue
                z = y.copy()
                z[a] -= 1
                z[b] += 1
                if (a, b) == (19, 5):
                    dest = -2
                elif a in (5, 19) or b in (5, 19):
                    dest = -1
                else:
                    dest = index[tuple(z)]
                row.append((a, b, dest))
        result.append(row)
    return result


def check(h, rows, p, candidate, side, clock=None, hit=None):
    """Check side*(R x - source) >= 0 for every row in 1200 F² S units."""
    for j, y in enumerate(h):
        total = 0
        s = candidate[j]
        for a, b, dest in rows[j]:
            value = s - (candidate[dest] if dest >= 0 else S if dest == -2 else 0)
            if clock in (a, b):
                # On an endpoint payment the answer was ready. Remove
                # it from the score for questions with no such payment.
                value += hit[j]
            side_value = side * value
            k = int(side_value < 0)
            total += side_value * 2 * p[y[a]][k] * p[y[b]][k]
        if clock is not None:
            assert hit[j] > 0
            total -= side * 165 * p[y[clock]][int(side > 0)] * F * hit[j]
        assert total >= 0


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    h, _ = echo.space(3)
    h = h[(h[:, 5] == 0) & (h[:, 19] == 1)]
    assert len(h) == 171
    index = {tuple(y): i for i, y in enumerate(h)}
    rows = directed(h, index)
    assert all(sum(dest == -2 for _, _, dest in row) == 1 for row in rows)
    p = [ready(k) for k in range(3)]
    # Floating point only proposes witnesses. Acceptance uses integers alone.
    R, reply, prob = echo.kernel(h, index, True)
    f = np.linalg.solve(R, reply)

    def enclosure(z, margin):
        return [[int(round(S * x)) + sign * margin for x in z] for sign in (-1, 1)]

    fbox = enclosure(f, 100)
    for vec, sign in zip(fbox, (-1, 1), strict=True):
        check(h, rows, p, vec, sign)
    vectors = []
    for i in (5, 19):
        paid = np.array(
            [
                sum(2 * prob[j, a] * prob[j, b] for a, b, _ in row if i in (a, b))
                for j, row in enumerate(rows)
            ]
        )
        v = np.linalg.solve(R, (165 * prob[:, i] - paid) * f / 1200 + reply)
        vbox = enclosure(v, 10000)
        for vec, bound, sign in zip(vbox, fbox, (-1, 1), strict=True):
            check(h, rows, p, vec, sign, i, bound)
        vectors.append(vbox)
    result = {}
    for group, ends in prepare.EDGES.items():
        y = np.zeros(20, int)
        y[list(ends) + [19]] = 1
        r = index[tuple(y)]

        def box(a, b):
            scale = 10**7
            return [int(a * scale), -(-b.numerator * scale // b.denominator)]

        result[group] = dict(
            probability=box(Q(fbox[0][r], S), Q(fbox[1][r], S)),
            ticks=[
                box(Q(v[0][r], fbox[1][r]), Q(v[1][r], fbox[0][r])) for v in vectors
            ],
        )
    for k in (0, 1):
        assert result["A"]["ticks"][k][1] < result["B"]["ticks"][k][0]
    return dict(scale=10**7, intervals=result)


def verify():
    result = collect()
    assert result == json.loads(OUT.read_text())
    return result


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        data = collect()
        OUT.write_text(json.dumps(data, indent=2) + "\n")
    else:
        data = verify()
    print(data)
