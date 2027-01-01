"""All mixtures of complete short cycles. Exact ranks and sharp entropy bounds."""

from collections import Counter
from fractions import Fraction as F
from gzip import decompress
import json
from pathlib import Path
from runpy import run_path

P = run_path(str(Path(__file__).with_name("predict.py")))

# Each endpoint gives sign, bound, sparse dual coefficients times the
# denominator, and counts of cycles in a realizing mixture.
ENDS = (
    (
        1,
        1,
        9,
        {
            0: 9,
            2: 6,
            4: 6,
            29: -11,
            30: 20,
            34: -5,
            41: -6,
            43: -19,
            44: -33,
            45: 12,
            50: 14,
            52: 38,
        },
        {0: 6, 1: 1, 25: 1, 35: 9, 56: 3, 64: 1, 70: 1, 91: 10, 99: 9, 106: 10, 112: 9},
    ),
    (
        -1,
        F(5, 3),
        27,
        {
            0: -45,
            1: 27,
            2: -33,
            3: 27,
            4: -33,
            29: 38,
            30: -68,
            34: 23,
            36: -6,
            41: 15,
            43: 55,
            44: 87,
            45: -30,
            50: -29,
            52: -98,
        },
        {46: 1, 76: 1, 88: 3, 97: 3, 104: 2, 110: 3, 118: 3, 124: 2},
    ),
)


def rank(rows):
    basis = {}
    for row in rows:
        r = list(map(F, row))
        for j, b in basis.items():
            if r[j]:
                r = [v - r[j] * w for v, w in zip(r, b, strict=True)]
        if any(r):
            k = next(i for i, z in enumerate(r) if z)
            basis[k] = [z / r[k] for z in r]
    return len(basis)


def mix(row, counts):
    return F(sum(row[j] * w for j, w in counts.items()), sum(counts.values()))


def bounds(rows, delta):
    for sign, value, den, dual, counts in ENDS:
        assert all(w > 0 for w in counts.values())
        assert all(mix(r, counts) == 0 for r in rows[1:])
        assert mix(delta, counts) == value
        assert dual[0] == den * sign * value
        for j, x in enumerate(delta):
            assert sum(w * rows[i][j] for i, w in dual.items()) <= den * sign * x
        print("Attained endpoint", value, "with", sum(counts.values()), "cycles")


def measured(chart, d, slots):
    """Compare the first measured cycle at every preparation with the certificate."""
    level = chart["level"]
    runs = json.loads(decompress((P["HERE"] / "four_cycles.gz").read_bytes()))
    initial = tuple(
        next(v for v in reversed(bytes.fromhex(w)) if v < 3) for w in chart["words"]
    )
    joint = [Counter(), Counter()]
    visits = set()
    labels = {}
    for ell, j, a, b, primer, first, *_ in runs:
        if ell != level:
            continue
        start, _ = P["replay"](
            d,
            slots,
            initial,
            [7] * j + [4] * a + [10] * b,
            list(map(bytes.fromhex, primer)),
        )
        end, t = P["replay"](
            d, slots, start, [1] * 865, list(map(bytes.fromhex, first))
        )
        assert end == start and not visits.intersection(t)
        visits.update(t)
        labels[min(t)] = (j, a, b)
        for c, h in zip([0, 3], joint, strict=True):
            for s in t:
                h[tuple(s[v] for v in P["R"]["CENTRES"][c]), d[c][s[c]]] += 1
    assert len(visits) == 108990 and len(labels) == 126
    q = []
    for c, h in zip([0, 3], joint, strict=True):
        ns = P["R"]["CENTRES"][c]
        pairs = triples = 0
        for t in {t for t, v in h}:
            allowed = [v for v, i in zip(ns, t, strict=True) if d[v][i] != c]
            assert len({h[t, v] for v in allowed}) == 1
            for v in allowed:
                mark = 4 - len(allowed)
                pairs += h[t, v] * mark * (mark - 1) // 2
                triples += h[t, v] * (mark == 3)
        assert triples == 141 * 126
        q.append(F(pairs, 126))
    assert q[0] == F(5893, 7)
    assert q[1] == 3 * q[0] - 1685 == F(5884, 7)
    print("Measured and predicted pair sums", *q)
    return [labels[t] for t in sorted(labels)]


def check(chart):
    level = chart["level"]
    doors, slots = P["R"]["contacts"](chart)
    d = [[v if v < 12 else -1 for v in row] for row in doors]
    records = P["catalogue"](d, slots)
    rows = [[1] * 126]
    two, three = [], []
    for centre, index in ((0, 1), (3, 2)):
        hist = [Counter(dict(meta[index])) for meta, _ in records]
        neighbours = P["R"]["CENTRES"][centre]
        for t in sorted({t for h in hist for t, _ in h}):
            allowed = [
                u for u, w in zip(neighbours, t, strict=True) if d[u][w] != centre
            ]
            for v in allowed[1:]:
                diff = [h[t, v] - h[t, allowed[0]] for h in hist]
                assert sum(diff) == 0
                rows.append(diff)

        def marked(t):
            return 1 + sum(
                d[u][w] == centre for u, w in zip(neighbours, t, strict=True)
            )

        for k, out in [(2, two), (3, three)]:
            out.append(
                [sum(n for (t, v), n in h.items() if marked(t) == k) for h in hist]
            )
    assert len(rows) == 57
    assert [sum(r) for r in three] == [141 * 126] * 2
    delta = [x - y for x, y in zip(*two, strict=True)]
    balance = [3 * x - y for x, y in zip(*two, strict=True)]
    assert sum(balance) == 839 * 126 and F(sum(delta), 126) == F(9, 7)
    m = rank(rows)
    assert m == {2: 16, 202: 15}[level]
    assert rank(rows + three + [balance]) == m
    assert rank(rows + three + two) == 16
    print(level, "constraint rank", m, "with both counts", 16)
    labels = measured(chart, d, slots)
    if level == 202:
        bounds(rows, delta)
        for _, _, _, _, counts in ENDS:
            print(
                "Preparation multiplicities",
                [(labels[i], k) for i, k in counts.items()],
            )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    for r in json.loads(decompress((P["THREE"] / "books.json.gz").read_bytes())):
        if r["kind"] == "work" and not r["priority"]:
            check(r)
