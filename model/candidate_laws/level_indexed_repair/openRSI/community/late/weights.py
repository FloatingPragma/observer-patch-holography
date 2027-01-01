"""Reconstruct all class weights and check why two fixed marks fail."""

from collections import Counter
from fractions import Fraction
from gzip import decompress
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

COSTS = (4, 17, 21, 26)
READ = ((17, 8), (21, 15), (26, 3))
SITES = ((19, 29), (88, 88), (19, 75), (48, 75))
HIST = (5, 10, 19, 33)
COUNTS = (
    (3, 3, 2, 2, 1, 1),
    (10, 10, 9, 5, 4, 3),
    (12, 12, 12, 6, 5, 4),
    (15, 15, 14, 7, 6, 5),
)
EXAMPLE = ((29, 50), (31, 71), (50, 75), (29, 75))


def rank(rows):
    """Rank over the rationals of marginal outcome frequencies on signatures."""
    pivots = {}
    for col in zip(*sorted(set(rows)), strict=True):
        for outcome in sorted(set(col)):
            x = [Fraction(a == outcome) for a in col]
            for i in range(len(x)):
                t = x[i]
                if not t:
                    continue
                if i not in pivots:
                    pivots[i] = [z / t for z in x]
                    break
                x = [z - t * y for z, y in zip(x, pivots[i], strict=True)]
    return len(pivots)


def equal_halves(rows, four):
    return all(
        Counter(a[:2]) == Counter(a[2:])
        for a in zip(*(rows[i] for i in four), strict=True)
    )


def collision(rows):
    """Two distinct equal mixtures with identical marginal distributions."""
    found = {}
    for i, j in combinations(range(len(rows)), 2):
        key = tuple(tuple(sorted(x)) for x in zip(rows[i], rows[j], strict=True))
        if key in found:
            a, b = found[key]
            assert len({a, b, i, j}) == 4 and equal_halves(rows, (a, b, i, j))
            return True
        found[key] = i, j
    return False


def inverse(rows):
    """Build the decoder on outcome probabilities and check every basis vector."""
    groups = {}
    for i, r in enumerate(rows):
        for j, x in enumerate(r):
            groups.setdefault((j, x), set()).add(i)
    known = {}
    sizes = []
    while len(known) < len(rows):
        more = {}
        for event, pool in groups.items():
            left = pool - known.keys()
            if len(left) != 1:
                continue
            i = next(iter(left))
            coef = Counter({event: 1})
            for other in sorted(pool - {i}):
                coef.subtract(known[other])
            if i not in more or sum(map(abs, coef.values())) < sum(
                map(abs, more[i].values())
            ):
                more[i] = coef
        assert more
        sizes.append(len(more))
        known.update(more)
    assert sizes == [42, 11, 2, 2, 1]
    for i, coef in known.items():
        for k, r in enumerate(rows):
            assert sum(coef[j, x] for j, x in enumerate(r)) == int(i == k)

    def spread(coef):
        total = 0
        for j, col in enumerate(zip(*rows, strict=True)):
            vals = [coef[j, x] for x in set(col)]
            total += max(vals) - min(vals)
        return total

    return max(map(spread, known.values()))


def audit(data):
    assert data["near"] == [3, 5, 7]
    assert data["order"] == ([7, 5, 3] if data["priority"] else [3, 5, 7])

    def channels(t):
        w = t["word"]
        return tuple(w.count(i) for i in range(3)) + tuple(
            w.count(data["order"].index(u) + 3) for u in data["near"]
        )

    all_pairs = {
        tuple(p): {int(k): v for k, v in ans.items()} for p, ans in data["pairs"]
    }
    assert len(all_pairs) == 169
    d = {p: t for p, t in all_pairs.items() if channels(t[4]) == COUNTS[0]}
    assert len(d) == 164
    for n, c in zip(COSTS, COUNTS, strict=True):
        for t in d.values():
            assert channels(t[n]) == c
            assert len(t[n]["marks"]) == sum(c[3:]) and t[n]["plan"] == [[0, 0, n]]

    def direction(p, n):
        return "".join("R" if x >= 3 else "P" for x in d[p][n]["word"])

    signs = {p: tuple(direction(p, n) for n in COSTS) for p in d}
    assert tuple(len(set(z)) for z in zip(*signs.values(), strict=True)) == HIST
    assert len(set(signs.values())) == 43 and rank(signs.values()) == 38
    assert (
        sha256(
            json.dumps(list(signs.items()), separators=(",", ":")).encode()
        ).hexdigest()
        == "38123279c11730ad076a61a2c84d2b6b6f816fd8cafe207db63bcd8632ef06f4"
    )
    full = {
        p: tuple(json.dumps(t[n], sort_keys=True) for n in COSTS) for p, t in d.items()
    }
    assert len(set(full.values())) == 58
    assert tuple(len(set(z)) for z in zip(*full.values(), strict=True)) == (
        10,
        22,
        38,
        49,
    )

    def mark(p, n, i):
        return d[p][n]["marks"][i - 1]

    def observe(p, chosen):
        return tuple(
            (tuple(d[p][n]["word"]), *(mark(p, j, i) for j, i in chosen if n == j))
            for n in COSTS
        )

    plain = {p: observe(p, []) for p in d}
    assert len(set(plain.values())) == 49
    assert equal_halves(plain, SITES)
    assert [(mark(p, 26, 3), direction(p, 26)[57]) for p in SITES] == [
        (17271, "R"),
        (17270, "P"),
        (17270, "R"),
        (17271, "P"),
    ]
    assert [mark(p, 21, 15) for p in SITES] == [17283, 17282, 17283, 17283]
    # Signatures of the complete records refine every proposed observation.
    reps = sorted({v: p for p, v in full.items()}.values())
    choices = [
        (n, i + 1)
        for n, c in zip(COSTS, COUNTS, strict=True)
        for i in range(sum(c[3:]))
    ]
    assert len(choices) == 49
    assert max(len({observe(p, [m]) for p in reps}) for m in choices) == 54
    successes = []
    for chosen in combinations(choices, 2):
        rows = [observe(p, chosen) for p in reps]
        if len(set(rows)) == 58:
            assert collision(rows)
            successes.append(chosen)
    assert len(successes) == 8 + int(data["priority"]) and READ[1:] in successes
    assert len({full[p] for p in EXAMPLE}) == 4
    assert equal_halves({p: observe(p, READ[1:]) for p in EXAMPLE}, EXAMPLE)
    rows = [observe(p, READ)[1:] for p in reps]
    assert len(set(rows)) == 58
    sensitivity = inverse(rows)
    assert sensitivity == 4

    def bit_view(p):
        return tuple(
            (tuple(d[p][n]["word"]), int(mark(p, n, i) == v))
            for (n, i), v in zip(READ, (17277, 17283, 17271), strict=True)
        )

    bits = [bit_view(p) for p in reps]
    assert len(set(bits)) == 58 and inverse(bits) == 4
    assert len({(r[0][0], r[1], r[2]) for r in bits}) == 58
    assert rank([(r[0][0], r[1], r[2]) for r in bits]) == 57
    assert rank([tuple(x for w in r for x in w) for r in bits]) < 58
    assert all(
        len({tuple(full[p][n] for n in js) for p in d}) < 58
        for js in combinations(range(4), 2)
    )
    assert (
        len({(observe(p, READ)[-1], full[p][0]) for p in d})
        == 46
        == len({observe(p, READ)[-1] for p in d})
    )
    assert sum(n == 1 for n in Counter(full.values()).values()) == 26
    assert (
        rank(
            [
                tuple(
                    (tuple(d[p][n]["word"]), str(d[p][n]["snapshots"])) for n in COSTS
                )
                for p in reps
            ]
        )
        == 58
    )
    print(
        "priority",
        data["priority"],
        "58 classes, two-mark choices separating classes",
        len(successes),
        "error factor",
        sensitivity,
    )
    return signs, sorted(
        sorted(p for p in d if full[p] == value) for value in set(full.values())
    )


def compare_controls():
    raw = decompress(Path(__file__).with_name("mixtures.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "0e0b818850bd0366637670cdd10bfb1f1b3a33cb29485196ec8ac2e0692ef615"
    )
    quad = ((10, 48), (23, 29), (10, 29), (23, 27))

    def twice_distance(words):
        return sum((Counter(words[:2]) - Counter(words[2:])).values())

    for group in json.loads(raw):
        replies = {tuple(p): v for p, v in group}
        assert tuple(replies) == SITES + quad
        for sites in (quad, SITES):
            for n in range(1, 27):
                ts = [replies[p][str(n)] for p in sites]
                equal_counts = len({tuple(sorted(t["word"])) for t in ts}) == 1
                whole = twice_distance([json.dumps(t, sort_keys=True) for t in ts])
                words = twice_distance([tuple(t["word"]) for t in ts])
                if sites == quad:
                    assert whole == 2 * int(n >= 10)
                    assert equal_counts == (n not in (2, 3, 20, 25))
                    assert words == int(n == 20)
                    if n not in (20, 25):
                        assert twice_distance([tuple(t["marks"]) for t in ts]) == 0
                    if n >= 10:
                        assert [(t["marks"][2], t["word"][21] >= 3) for t in ts] == [
                            (17270, True),
                            (17271, False),
                            (17271, True),
                            (17270, False),
                        ]
                else:
                    assert whole == int(n in (15, 16, 20, 21)) + 2 * int(n >= 25)
                    assert equal_counts == (n not in (15, 16, 20, 25))
                    assert words == int(n in (15, 16, 20))


def main():
    compare_controls()
    raw = decompress(Path(__file__).with_name("reports.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "58648966f3c2caec0232fe75197c37857154043e01a0b664810c01240bff733e"
    )
    a, b = json.loads(raw)
    assert a["priority"] is False and b["priority"] is True
    assert audit(a) == audit(b)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
