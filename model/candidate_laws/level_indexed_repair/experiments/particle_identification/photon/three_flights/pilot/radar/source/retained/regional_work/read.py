"""Verify the held source-first geometry from the region's outward payments."""

from collections import Counter
from fractions import Fraction as Q
import gzip
import json
from math import isqrt, log, sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
G = run_path(str(HERE / "geometry.py"))
B, S, R, N = (G[k] for k in ("BUYERS", "SOURCES", "REGION", "DOSES"))


def load(stage):
    with gzip.open(HERE / (stage + ".json.gz")) as stream:
        return json.load(stream)


def bid(books, h, chart):
    passed = []
    for words in books:
        if not words:
            passed.append(False)
            continue
        (outgoing,) = bytes.fromhex(words[str(h)])
        who = chart[str(h)][0][outgoing % 8]
        (incoming,) = bytes.fromhex(words[str(who)])
        assert set(map(int, words)) == {h, who} and outgoing % 8 < 3
        assert (
            incoming % 8 == 3 + chart[str(who)][1].index(h)
            and incoming // 8 == outgoing // 8
        )
        passed.append(True)
    cost = passed.index(True)
    assert passed == [j >= cost for j in range(3)]
    return cost


def bounds(x):
    scale = 10**16
    floor = isqrt(x.numerator * scale**2 // x.denominator)
    return Q(floor, scale), Q(floor + 1, scale)


def fixed_volume(shapes):
    # The unnormalised q annihilates probabilities, total occupancy and volume.
    area = []
    volume = []
    for faces, vol in shapes:
        low, high = zip(*(bounds(x) for x in faces), strict=True)
        area.append((sum(low), sum(high)))
        volume.append(bounds(vol))

    def combine(weights, intervals):
        low = high = 0
        for w, (a, b) in zip(weights, intervals, strict=True):
            low += min(w * a, w * b)
            high += max(w * a, w * b)
        return low, high

    rows = ((0, 1, -1, 0), (-1, 0, 2, -1), (1, -2, 0, 1), (0, 1, -1, 0))
    q = [combine(row, volume) for row in rows]
    if q[0][1] < 0:
        q = [(-b, -a) for a, b in q]
    assert q[0][0] > 0
    residual = [
        tuple(x * y for x in u for y in v) for u, v in zip(q, area, strict=True)
    ]
    lower = sum(map(min, residual))
    upper = sum(map(max, residual))
    assert lower * upper > 0
    qv = [float((a + b) / 2) for a, b in q]
    norm = max(map(abs, qv))
    qv = [v / norm for v in qv]
    mean_area = float((lower + upper) / 2) / norm
    dcount = 2 * qv[0] * log(2)
    return qv, mean_area, dcount


def main():
    early, late, rim = (load(k) for k in ("source-first", "source-last", "rim"))
    totals = Counter()
    for width in ("2", "3"):
        first, last, wall = (d[width] for d in (early, late, rim))
        chart = last["chart"]
        assert all(
            d["chart"] == chart and d["originalBids"] == last["originalBids"]
            for d in (first, wall)
        )
        assert [bid(last["originalBids"][str(h)], h, chart) for h in S] == [2, 1]
        for k in range(4):
            assert [bid(first[str(k)]["bid"][str(h)], h, chart) for h in S] == [
                2 - ((k >> i) & 1) for i, h in enumerate(S)
            ]
        for n in N:
            shapes = []
            measured = []
            control = []
            for mask in range(4):
                scalar = {}
                for buyer in B:
                    key = f"{n}/{buyer}"

                    def charges(books):
                        return G["charges"](books, chart)

                    added = charges(last[str(mask)][key])
                    outflow = sum(
                        x for (a, b), x in added.items() if a in R and b not in R
                    )
                    inflow = sum(
                        x for (a, b), x in added.items() if a not in R and b in R
                    )
                    assert outflow - inflow == mask.bit_count()
                    totals["max outward"] = max(totals["max outward"], outflow)
                    totals["max inward"] = max(totals["max inward"], inflow)
                    blank = charges(last["vacant"][key])
                    actual = charges(first[str(mask)][key])
                    correct, erased = (
                        charges(wall[str(mask)][key][k]) for k in ("directed", "total")
                    )
                    assert all(v == blank[p] + added[p] for p, v in actual.items())
                    assert all(
                        added[p] == v for p, v in correct.items() if p[0] not in R
                    )
                    totals["directed buyer"] += 1
                    scalar[buyer] = {}
                    for h in B:
                        peers = chart[str(h)][0]
                        exterior = correct if h not in R else added
                        assert sum(blank[h, p] + exterior[h, p] for p in peers) == sum(
                            actual[h, p] for p in peers
                        )
                        scalar[buyer][h] = sum(
                            blank[h, p] + (erased if h not in R else added)[h, p]
                            for p in peers
                        )
                squared = G["ranges"](G["columns"](first, n, mask, "source-first"), n)
                assert squared == G["ranges"](
                    G["columns"](last, n, mask, "source-last"), n
                )
                measured.append(squared)
                shapes.append(G["measure"](squared))
                control.append(G["ranges"](scalar, n))
            nonadd = sum(
                measured[3][p] + measured[0][p] != measured[1][p] + measured[2][p]
                for p in G["PAIRS"]
            )
            missed = sum(
                control[k][p] != measured[k][p] for k in (1, 2, 3) for p in G["PAIRS"]
            )
            exterior = [p for p in G["PAIRS"] if not (set(p) & R)]

            def face_squared(table):
                x, y, z = (table[p] for p in exterior)
                return (2 * (x * y + x * z + y * z) - x * x - y * y - z * z) / 16

            wrongfaces = sum(
                face_squared(control[k]) != face_squared(measured[k]) for k in (1, 2, 3)
            )
            totals["scalar misses"] += missed
            totals["wrong exterior areas"] += wrongfaces
            totals["nonadd"] += nonadd
            q, da, ds = fixed_volume(shapes)
            print(
                f"collar {width}, dose {n}: areas {[round(sum(map(sqrt, f)), 8) for f, _ in shapes]}; "
                f"fixed-volume dA={da:+.9f}, total-count dS={ds:+.9f}, "
                f"scalar range misses {missed}/18, nonadditive {nonadd}/6"
            )
    assert totals == {
        "directed buyer": 128,
        "scalar misses": 127,
        "wrong exterior areas": 24,
        "nonadd": 36,
        "max outward": 13,
        "max inward": 11,
    }
    print(dict(totals))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
