"""Compare D's path to each reader with both paths back, on all 24 tours."""

from collections import Counter
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

C = run_path(str(Path(__file__).resolve().parents[1] / "community/cut_entropy.py"))
E = C["E"]


def chains(state, doors, w):
    order = (2 - w, 1, w)
    selected = (doors[0].index(-1), doors[1].index(4), doors[2].index(4))
    outlets = [i for i, v in enumerate(doors[3]) if v == 4]
    last = [doors[i][s] for i, s in enumerate(state)]

    def end(i):
        seen = set()
        while last[i] in range(4):
            assert i not in seen
            seen.add(i)
            i = last[i]
        return i

    d = end(3)
    h, events = E["sample"](state, doors, w)
    named = list(events)
    for i, j in zip((*order, 3), "UBWD", strict=True):
        k = end(i)
        if k == 3:
            named.append("chart" + j + "D")
        elif state[k] == selected[k]:
            named.append("chart" + j + "UBW"[order.index(k)])
    if h[1] and "l" in events and "r" in events:
        named.append("chain")
    if last[3] == w:
        named.append("p")
    if "volume" in named and d == 3:
        named.append("Q" + str(outlets.index(state[3])))
    for i, v in zip(order, "UBW", strict=True):
        if d == i and state[i] == selected[i]:
            named.append("F" + v)
        if end(i) == 3:
            named.append("G" + v + str(outlets.index(state[3])))
    return h, tuple(named)


PATH = "UBWD"
UNIT = ((21, 8, 3, 1), (8, 24, 9, 3), (3, 9, 24, 8), (1, 3, 8, 21))
DELTA = F(3, 55)


def matrix(p, k):
    return tuple(
        tuple(p["chart" + i + j] / (2 * k if j == "D" else 1) for j in PATH)
        for i in PATH
    )


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def multiply(a, b):
    return tuple(tuple(dot(r, c) for c in zip(*b, strict=True)) for r in a)


def det(m):
    if not m:
        return 1
    return sum(
        (-1) ** j * b * det([row[:j] + row[j + 1 :] for row in m[1:]])
        for j, b in enumerate(m[0])
    )


def volume(g):
    """Squared parallelepiped from actual readers, with D the origin."""
    return det(
        [[g[i][j] - g[i][3] - g[3][j] + g[3][3] for j in range(3)] for i in range(3)]
    )


def chart(p, a, c, k):
    t = (c - 2) / (2 * k)
    g = 2 * k * t / (1 - t)
    laplace = ((a, -1, 0, 0), (-1, 3, -1, 0), (0, -1, 2 + g, -g), (0, 0, -g, 2 * k + g))
    m = matrix(p, k)
    assert multiply(m, laplace) == tuple(tuple(int(i == j) for j in PATH) for i in PATH)
    assert det(m) == DELTA * (1 - t) / (2 * k) == (p["Q0"] + p["Q1"]) / (2 * k)
    assert volume(m) == (a + 1 + 2 * k) * det(m)
    assert p["chain"] == g * volume(m)
    if a == 3 and k == 1:
        assert m == tuple(tuple(F(b, 55) for b in r) for r in UNIT)
        assert volume(m) == F(6, 55)
        projected = tuple(tuple(b - F(1, 6) for b in r) for r in m)
        assert det(projected) == 0 and volume(projected) == volume(m)
        assert det([r[:3] for r in projected[:3]]) == F(2, 165)
        signs = (1, -1, 1, -1)
        approx = [
            [b - F(signs[i] * signs[j], 18) for j, b in enumerate(r)]
            for i, r in enumerate(m)
        ]
        assert det(approx) == 0 and approx[0][2] == -F(1, 990)
        for shift in (F(1, 3), -F(1, 3)):
            alt = [list(r) for r in m]
            alt[0][3] += shift
            alt[3][0] += shift
            assert det(alt) == 0


def paths(counts):
    return tuple(counts["F" + i] for i in PATH[:3]), tuple(
        (counts["G" + i + "0"] + counts["G" + i + "1"]) / F(2) for i in PATH[:3]
    )


def triples(counts):
    f, r = paths(counts)
    assert 3 * f[1] == f[0] + f[2]
    assert 3 * r[1] == r[0] + r[2]
    assert 3 * counts["p"] == 5 * f[2] - f[0]
    assert f[0] + counts["Q0"] + counts["Q1"] == counts["volume"]


def inspect(tour):
    census = E["census"]
    measured = census(tour, lambda _: 1)
    assert paths(measured) == ((1, 3, 8), (1, 3, 8))
    for name in "01":
        assert tuple(measured["G" + i + name] for i in PATH[:3]) == (1, 3, 8)
        assert measured["Q" + name] == 1
    assert measured["p"] == 13
    chart(E["probabilities"](measured), F(3), F(8, 3), F(1))
    for h in {h for h, _ in tour}:
        counts = census(tour, lambda b: int(b == h))
        triples(counts)
        x, z = E["flags"](h)
        vector = ((1, 2, 5), (0, 1, 3))[x]
        f, r = paths(counts)
        assert f == tuple(a * int(h[2] is None) for a in vector)
        assert r == tuple(F(a * z, 2) for a in vector)
        assert counts["N"] == (8, 5, 5, 3)[2 * x + z]
        # Coefficients of 1,z,v,v*z in the three-reader terminal matrix.
        observed = tuple(tuple(counts["chart" + i + j] for j in "UBW") for i in "UBW")
        assert (
            observed
            == (
                ((5, 2, 1), (2, 4, 2), (1, 2, 5)),
                ((3, 1, 0), (1, 2, 0), (0, 0, 0)),
                ((0, 0, 0), (0, 2, 1), (0, 1, 3)),
                ((0, 0, 0), (0, 1, 0), (0, 0, 0)),
            )[2 * x + z]
        )
        assert counts["chain"] == ((3 - 2 * x) if h[2] is None else z * (1 - x))
        assert counts["Q0"] + counts["Q1"] == int(h[2] is not None and x == z == 0)
    # All splits below change only the comparison weights, not the books.
    for a in (F(23, 8), F(25, 8)):
        c = (56 / (3 * a - 1) + 1) / 3
        for k in (F(1), 1 - (a - 3), F(5, 4)):
            t = (c - 2) / (2 * k)

            def weight(h):
                x, z = E["flags"](h)
                return (
                    3
                    * (a - 2) ** x
                    * ((c - 2) / 2 if z else (t if h[2] is None else (1 - t) / 2))
                )

            assert all(weight(h) > 0 for h, _ in tour)
            p = E["probabilities"](census(tour, weight))
            assert E["geometry"](p) == (a, c) and p["volume"] == DELTA
            chart(p, a, c, k)
            triples(p)
            f, r = paths(p)
            assert r == tuple(k * b for b in f)
            assert p["p"] == t * (5 * a - 2) * DELTA
    # Alter one labelled pair of D exits, leaving every pooled path intact.
    skew = census(
        tour, lambda h: int(E["flags"](h) == (0, 1)) * (1 if h[2] == 0 else -1)
    )
    assert paths(skew) == ((0, 0, 0), (0, 0, 0))
    assert skew["GW0"] == 5 and skew["GW1"] == -5 and skew["p"] == 0

    # Weight derivatives per unit a, normalized to total 55.
    def changes(x0, x1):
        def slope(h):
            x, z = E["flags"](h)
            if z:
                return x - F(21, 16)
            dx = (x0, x1)[x]
            return x + (dx if h[2] is None else -dx / 2)

        out = census(tour, slope)
        assert (
            out["N"] == out["volume"] == 0 and out["bw"] == 3 and out["ub"] == -F(21, 8)
        )
        triples(out)
        return out

    for rate in (F(0), F(-21, 16), F(79, 16), F(-63, 16)):
        dx = -F(21, 16) - rate
        dp = changes(dx, dx)
        f, r = paths(dp)
        assert r == tuple(b + rate * c for b, c in zip(f, (1, 3, 8), strict=True))
        assert dp["p"] == -F(193, 16) - 13 * rate == 5 - 13 * (dp["Q0"] + dp["Q1"])
        # The four-reader volume is (a+1+2k) times Q/k.
        slope = (1 + 2 * rate) + 6 * ((dp["Q0"] + dp["Q1"]) / 2 - rate)
        assert slope == 6 * (F(79, 96) - rate / 6)
        assert dp["chain"] == slope + 6 * (-F(63, 32) - rate / 2)
        assert (slope == 0) == (rate == F(79, 16))
    assert changes(F(0), F(0))["p"] == 5
    for dx, dy in ((-1, 2), (1, 0), (0, 1)):
        dp = changes(dx - F(21, 16), dy - F(21, 16))
        f, r = paths(dp)
        gaps = tuple(a - b for a, b in zip(f, r, strict=True))
        assert gaps == (dx, 2 * dx + dy, 5 * dx + 3 * dy)
        assert dp["p"] + F(193, 16) == 8 * dx + 5 * dy
        if dy == 2:
            assert gaps == (-1, 0, 1)


def main():
    raw = decompress((E["FOUR"] / "books.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "264a80bc1e7e97ea3a82ae38d42497f719d4813bf87177f1c2fc5c1645bc4028"
    )
    count = Counter()
    for row in json.loads(raw):
        if row["funds"] != 5400:
            continue
        w, doors, words, n, overlaps = E["R"]["replay"](row)
        assert not overlaps
        states = E["R"]["trips"](doors, words, n)
        for start in (81, 136):
            tour = [chains(s, doors, w) for s in states[start : start + 55]]
            assert len(set(tour)) == 55
            inspect(tour)
            count[w] += 1
    assert count == {0: 12, 2: 12}
    C["target"]()
    print(
        "24 tours. Both D exits 1,3,8. Fixed reciprocity -193/16. Four-reader squared parallelepiped volume 6/55."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
