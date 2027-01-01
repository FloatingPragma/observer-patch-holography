"""Sharp common visibility on five live preparations, both transverse pairs."""

from fractions import Fraction as F
from collections import Counter
from math import isqrt
from pathlib import Path
from runpy import run_path

Bounds = run_path(str(Path(__file__).with_name("robustness.py")))["Interval"]


def root(q):
    scale = 10**32
    return Bounds(
        F(isqrt(int(q.lo * scale**2)), scale), F(isqrt(int(q.hi * scale**2)) + 1, scale)
    )


def proof(r):
    b0 = 4 + 10 * r * r
    t = (root(b0 * b0 + 4 * r * r * (41 + 54 * r)) - b0) / 2
    c = 1 / (42 - 12 * t + 54 * r)
    h = t * c
    a = 1 - (1 - 2 * t) * c
    b = 1 - (1 + 2 * t) * c
    k = 1 - (1 + t) * (1 + t) * c
    assert c.lo > 0 and a.lo > 0 and k.lo > 0
    u, v = b + h, h - b / 2
    j, ell = h + c, c - h / 2
    p = k / (8 * a * a * r)
    d = k / (24 * a * (1 + r) * ell)
    z = (-7 * k / 144 - 2 * v * ell * p) / (u * j)
    w = a * a * (1 + r * r) * p / k - F(1, 4)
    e = -2 * v * a * (1 + r) * d / k - F(7, 12)
    y = (z * u * u + 2 * p * v * v) / k - w / 2 - F(49, 144)
    assert all(value.lo > 0 for value in (z, p + d, p - d, y, w + e, w - e))
    return z * j * j + 2 * p * ell * ell - k / 144, root(k)


def receipts():
    source = run_path(str(Path(__file__).with_name("reciprocity.py")))["SRC"]
    live = run_path(str(source["HERE"] / "live" / "read.py"))
    tally = Counter()
    for _, _, pairs, pulse in live["source_words"]():
        if pulse is None:
            continue
        dates = list(live["dates"](pairs))
        late = []
        for i in (0, 1, 2, 4, 7):
            selected = list(live["keep"](dates, i))
            assert len(selected) == 8
            score = [(live["R"]["sign"](i & v), v) for _, _, v in selected]
            counts = tuple(
                sum(s for s, y in score if y == code) for code in (1, 2, 5, 6, 7)
            )
            assert (
                counts
                == {
                    0: (1, 1, 1, 1, 4),
                    1: (-2, 1, -2, 1, -2),
                    2: (1, -2, 1, -2, -2),
                    4: (1, 1, -2, -2, -2),
                    7: (-2, -2, 1, 1, -2),
                }[i]
            )
            for j in (0, 1, 2, 4, 7):
                expected = (
                    8 if i == j else (-4 if 0 in (i, j) or (i < 4) == (j < 4) else 2)
                )
                assert sum(s * live["R"]["sign"](j & v) for s, v in score) == expected
            late.append(
                sum(
                    live["R"]["sign"](i & v) * (1 if pairs[j + 3][0] else -1)
                    for t, j, v in selected
                )
            )
        tally[tuple(late)] += 1
    assert tally == {(4, -6, 0, -6, 0): 128, (4, -6, 0, 0, -6): 128}
    print(dict(tally))
    from itertools import product

    for a, b, c, d, e in product((-1, 1), repeat=5):
        z = a + b + c + d + 4 * e
        x = -a + b - c + d
        y = a + b - c - d
        score = z * z + 3 * (x * x + y * y)
        assert score <= 60 or (score == 64 and x * y == 0)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    lo, hi = F("0.025748930"), F("0.025748933")
    left = proof(Bounds(lo))[0]
    right = proof(Bounds(hi))[0]
    whole, v = proof(Bounds(lo, hi))
    assert (left * right).hi < 0
    assert v.inside("0.9882227529", "0.9882227531")
    print(float(v.lo), float(v.hi))
    receipts()
