"""Replay seven midpoint sections and the two-sided entropy test."""

from collections import Counter
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
from itertools import combinations
import json
from math import isclose, log, prod, sqrt
from pathlib import Path
from runpy import run_path

R = run_path(str(Path(__file__).resolve().parents[1] / "reciprocity.py"))
E = R["E"]
PAIRS = tuple(combinations(range(3), 2))
PLANES = {
    "U": (0, 0, 1),
    "D": (1, 0, 0),
    "W": (1, 1, 0),
    "B": (0, 1, 1),
    "UB": (0, 1, 0),
    "UW": (1, 1, 1),
    "UD": (1, 0, -1),
}


def sections(states, doors, w):
    tour = [R["chains"](s, doors, w) for s in states]
    m = R["matrix"](E["probabilities"](E["census"](tour, lambda _: 1)), F(1))
    assert R["volume"](m) == F(6, 55)
    h = [
        [m[i + 1][j + 1] - m[i + 1][j] - m[i][j + 1] + m[i][j] for j in range(3)]
        for i in range(3)
    ]
    gram = [
        [55 * (h[i][k] * h[j][q] - h[i][q] * h[j][k]) for k, q in PAIRS]
        for i, j in PAIRS
    ]
    assert gram == [[14, -6, 4], [-6, 15, -6], [4, -6, 14]]
    values = {
        name: R["dot"](v, [R["dot"](row, v) for row in gram])
        for name, v in PLANES.items()
    }

    order = (2 - w, 1, w, 3)
    count, exits = Counter(), Counter()
    for state in states:
        dest = [doors[i][state[i]] for i in range(4)]
        left, mid, right = [
            dest[i] == j or dest[j] == i for i, j in zip(order, order[1:])
        ]
        bonds = left + mid + right
        end = False
        if bonds == 3:
            (out,) = [i for i in order if dest[i] not in order]
            exits[out] += 1
            end = out in (order[0], order[-1])
        count["U"] += mid and right
        count["D"] += left and mid
        count["W"] += left and (mid != right)
        count["B"] += right and (left != mid)
        count["UB"] += left and right
        count["UW"] += bonds == 2 or (bonds == 3 and not end)
        count["UD"] += (mid and left != right) or end
    assert tuple(exits[i] for i in order) == (2, 1, 1, 2)
    assert (
        count == values == dict(zip(PLANES, (14, 14, 17, 17, 15, 27, 20), strict=True))
    )
    return values


def hist(states, readers):
    return tuple(sorted(Counter(tuple(s[i] for i in readers) for s in states).values()))


def factor(counts):
    assert sum(counts) == 55
    return prod(n**n for n in counts)


def compare(old, new):
    # Physical indices stay A,B,C,D when W changes.
    a, b, c, d = range(4)
    end, inner = (13, 21, 21), (15, 16, 24)
    assert [hist(old, [i]) for i in range(4)] == [end, inner, inner, end]
    assert [hist(new, [i]) for i in range(4)] == [inner, inner, end, end]
    assert factor(inner) > factor(end)
    drop = log(F(factor(inner), factor(end))) / 55
    eta = 8 * sqrt(55) * drop / (sqrt(17) - sqrt(14))

    initial = hist(old, [a, b])
    left, right = hist(new, [a, b]), hist(new, [c, d])
    assert initial == hist(old, [c, d]) == (5,) * 3 + (8,) * 5
    assert left == (4,) + (6,) * 4 + (9,) * 3
    assert right == (3,) + (5,) * 4 + (8,) * 4
    assert hist(new, [a, d]) == hist(new, [b, c]) == initial
    assert hist(old, [a, d]) == right and hist(old, [b, c]) == left
    assert (
        hist(old, [a, c]) == hist(old, [b, d]) == hist(new, [a, c]) == hist(new, [b, d])
    )
    loss = F(factor(left), factor(initial))
    gain = F(factor(initial), factor(right))
    assert loss == F(3**78, 2**88 * 5**15) > 1
    assert gain == F(2**24, 3**3 * 5**5) > 1
    x, y = log(loss) / 55, log(gain) / 55
    gap = x + y
    price = eta * (sqrt(20) - sqrt(15)) / (4 * sqrt(55))
    assert 0 < price < x
    room = log(8) - log(55) + log(factor(initial)) / 55
    assert isclose(room, 0.02336709015109073) and room < y + price
    # Smallest possible maximum deficit, allowing separate or shared ceilings.
    for cost, separate in (((x - y) / 2, gap / 2), (price, y + price)):
        changes = (cost - x, cost + y)
        assert isclose(max(map(abs, changes)), separate)
        assert isclose(max(0, *changes) - min(0, *changes), gap)
    return eta, x, y, gap, y + price


def main():
    raw = decompress((E["FOUR"] / "books.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "264a80bc1e7e97ea3a82ae38d42497f719d4813bf87177f1c2fc5c1645bc4028"
    )
    records = {2: [], 0: []}
    for row in json.loads(raw):
        if row["funds"] != 5400:
            continue
        w, doors, words, n, overlaps = E["R"]["replay"](row)
        assert not overlaps
        states = E["R"]["trips"](doors, words, n)
        for start in (81, 136):
            tour = states[start : start + 55]
            assert len(set(tour)) == 55
            sections(tour, doors, w)
            records[w].append(tour)
    assert len(records[0]) == len(records[2]) == 12
    # Each opening gives the same histograms on all placements and both tours.
    (result,) = {
        compare(old, new) for old, new in zip(records[2], records[0], strict=True)
    }
    print("24 tours, 7 sections each. Singleton gain, loss, rise, gap, CD budget floor")
    print(*result)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
