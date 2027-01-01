"""The two endpoints on a single four-reader tour. No new settlements."""

from collections import Counter, defaultdict
from fractions import Fraction as F
import gzip
from hashlib import sha256
from itertools import combinations, product
import json
from math import log
from pathlib import Path
from runpy import run_path

FOUR = Path(__file__).resolve().parents[1] / "four"
R = run_path(str(FOUR / "read.py"))
DELTA = F(3, 55)


def sample(state, doors, w):
    """The two selected ends are u and w, with w adjacent to D."""
    u, b, d = 2 - w, 1, 3
    dest = [doors[i][s] for i, s in enumerate(state)]
    selected = [doors[0].index(-1), doors[1].index(4), doors[2].index(4)]
    ends = [dest[i] == b for i in (u, w)]
    hits = [state[i] == selected[i] for i in (u, b, w)]
    bonds = [ends[0] or dest[b] == u, ends[1] or dest[b] == w]
    visible = [name for name, hit in zip("ubwlr", hits + bonds, strict=True) if hit]
    events = ["N", *visible, *("".join(pair) for pair in combinations(visible, 2))]
    if all(hits):
        events.append("volume")
    for label, to_b, exit_hit in zip("UW", ends, hits[::2], strict=True):
        events.append(label + ("B" if to_b else "E" if exit_hit else "X"))
    spare = not hits[0] and not ends[0]
    branch = dest[w] == d or dest[d] == w
    outlets = [i for i, j in enumerate(doors[d]) if j == R["SINK"]]
    drain = outlets.index(state[d]) if state[d] in outlets else None
    # Pool W's three doors with D's return or either numbered outlet.
    label = "B" if ends[1] else "E" if hits[2] else "X"
    events.append(("WD", label, drain))
    return (spare, branch, drain), tuple(events)


def flags(hidden):
    x, branch, drain = hidden
    return int(x), int(branch and drain is not None)


def census(tour, weight):
    result = Counter()
    for hidden, events in tour:
        amount = weight(hidden)
        for event in events:
            result[event] += amount
    return result


def probabilities(counts):
    return {k: F(v, counts["N"]) for k, v in counts.items()}


def geometry(p):
    """Recover the inverse Gram via the bond pairs and test its determinant."""
    v = p["volume"]
    a, b, c = (p[i] / v for i in ("bw", "uw", "ub"))
    assert b == 3
    assert p["wl"] == v * (a + b - 2) and p["ur"] == v * (b + c - 2)
    assert p["lr"] == v * (a + b + c - 4)
    if v * (3 * a * c - a - c) != 1:
        return None
    U, B, W = (3 * c - 1) * v, a * c * v, (3 * a - 1) * v
    assert (p["u"], p["b"], p["w"]) == (U, B, W)
    assert p["l"] == U + B - 2 * c * v and p["r"] == B + W - 2 * a * v
    assert (p["ul"], p["bl"]) == (c * v, c * v)
    assert (p["br"], p["wr"]) == (a * v, a * v)
    assert p["UB"] == U - c * v and p["WB"] == W - a * v
    return a, c


def filters(tour):
    keys = {h for h, _ in tour}
    assert Counter(map(flags, keys)) == {(0, 0): 3, (1, 0): 3, (0, 1): 2, (1, 1): 2}
    for h in keys:
        i, j = flags(h)
        assert sum(k == h for k, _ in tour) == (8, 5, 5, 3)[2 * i + j]
    shapes = defaultdict(set)
    zeros = misses = passes = 0
    for bits in product((0, 1), repeat=10):
        chosen = dict(zip(keys, bits, strict=True))
        m = Counter(flags(key) for key in keys if chosen[key])
        counts = census(tour, chosen.get)
        if counts["volume"] == 0:
            zeros += 1
            continue
        p = probabilities(counts)
        shape = geometry(p)
        assert (shape is None) == (m[0, 0] * m[1, 1] != m[0, 1] * m[1, 0])
        if shape is None:
            misses += 1
        else:
            passes += 1
            shapes[p["volume"]].add(tuple(sorted(shape)))
    assert (zeros, misses, passes) == (128, 688, 208)
    assert len(shapes) == 13 and all(len(s) == 1 for s in shapes.values())


def tangent(tour):
    p = probabilities(census(tour, lambda _: 1))
    assert p["volume"] == DELTA and geometry(p) == (3, F(8, 3))
    # Mathematical comparison curves on the measured support, not new samples.
    for x in (F(7, 8), F(9, 8)):
        z = (56 / (5 + 3 * x) - 5) / 3
        weights = {
            (i, j): x**i * (3 * z / 2) ** j for i, j in product(range(2), repeat=2)
        }
        q = probabilities(census(tour, lambda h: weights[flags(h)]))
        assert q["volume"] == DELTA and geometry(q) == (2 + x, 2 + z)
    # Derivative per observed unit of x, via exact covariances at the native tour.
    slope = census(tour, lambda h: 16 * flags(h)[0] - 21 * flags(h)[1])
    dp = {k: (slope[k] - v * slope["N"]) / (16 * 55) for k, v in p.items()}
    assert dp["volume"] == 0 and dp["bw"] == DELTA and dp["ub"] == -F(7, 8) * DELTA
    assert 3 * sum(dp[i] for i in "ubw") - 2 * (dp["bw"] + dp["ub"]) == DELTA
    for end, base, change in [
        ("U", (13, 21, 21), (-42, 105, -63)),
        ("W", (15, 16, 24), (48, -120, 72)),
    ]:
        readings = [end + e for e in "BXE"]
        assert tuple(55 * p[k] for k in readings) == base
        assert tuple(440 * dp[k] for k in readings) == change
        assert -sum(float(dp[k]) * log(p[k]) for k in readings) < 0
    joint = [k for k in p if isinstance(k, tuple) and k[0] == "WD"]
    assert len(joint) == 8
    for k in joint:
        _, label, drain = k
        assert label != "X" or drain is not None
        assert p[k] * (2 if label == "X" else 3) == p["W" + label]
    pooled = -sum(float(dp[k]) * log(p[k]) for k in joint)
    assert abs(pooled - 6 / 55 * log(8 / 5)) < 1e-14
    # Larger entropy magnitude and smaller area magnitude force a larger gain.
    assert F(8, 5) ** 8 > F(21, 13) ** 7
    assert (dp["ub"] / dp["bw"]) ** 2 * p["bw"] / p["ub"] == F(441, 512) < 1


def check():
    raw = gzip.decompress((FOUR / "books.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "264a80bc1e7e97ea3a82ae38d42497f719d4813bf87177f1c2fc5c1645bc4028"
    )
    tours = 0
    for row in json.loads(raw):
        if row["funds"] != 5400:
            continue
        w, doors, words, n, overlaps = R["replay"](row)
        assert not overlaps
        states = R["trips"](doors, words, n)
        for start in (81, 136):
            tour = [sample(st, doors, w) for st in states[start : start + 55]]
            assert len(set(tour)) == 55
            tangent(tour)
            if not tours:
                support = set(tour)
                filters(tour)
            assert set(tour) == support
            tours += 1
    assert tours == 24
    print(
        "24 measured tours. Both conditional entropy slopes negative, area slopes opposite."
    )
    print(
        "1,024 filters of the first tour. 128 zero volume, 688 inconsistent, 208 compatible."
    )
    print("13 compatible volumes, one shape per volume.")
    print("Pooling W and D reverses the entropy sign. The two required gains differ.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
