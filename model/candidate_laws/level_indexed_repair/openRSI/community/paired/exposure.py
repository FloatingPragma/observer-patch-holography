"""A controlled change of the registered entropy with fixed local work surveys."""

from collections import Counter
from fractions import Fraction
from gzip import decompress
from hashlib import sha256
from itertools import combinations, product
import json
from math import gcd
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "predict.py"))
G = run_path(str(P["THREE"] / "closure/geometry.py"))
LABELS = list(product(range(14), range(3), range(3)))
BRANCH = (3, 6, 7, 8, 9, 10, 11)
N = 126 * 865

# Top left 2 by 2 entries for each j. Complete to zero row and column sums.
TOP = (
    (3, -4, 2, 6),
    (0, -5, 3, -12),
    (-5, 10, -3, 2),
    (9, -11, -1, 8),
    (-5, 0, 7, -11),
    (-2, 10, -8, 7),
    (8, -9, 2, 0),
    (-9, 4, 8, -10),
    (2, 3, -9, 9),
    (5, -10, 6, -3),
    (-4, 6, -1, 0),
    (0, 1, -3, 10),
    (2, -8, 1, -4),
    (-4, 13, -4, -2),
)
EDIT = [
    z
    for a, b, c, d in TOP
    for z in (a, b, -a - b, c, d, -c - d, -a - c, -b - d, a + b + c + d)
]


def dot(row):
    return sum(x * n for x, n in zip(EDIT, row, strict=True))


def bins(values):
    return [[int(x == k) for x in values] for k in set(values)]


def rank(rows):
    """Integer row operations, with division only by a common factor."""
    basis = {}
    for row in rows:
        while any(row):
            j = next(i for i, x in enumerate(row) if x)
            if j not in basis:
                basis[j] = row
                break
            old = basis[j]
            row = [old[j] * x - row[j] * y for x, y in zip(row, old, strict=True)]
            g = gcd(*row)
            if g > 1:
                row = [x // g for x in row]
    return len(basis)


def bounds(d, tours, c):
    # Check the available-choice ceiling at reference, then bound its loss.
    peers = G["R"]["CENTRES"][c]
    base, change = Counter(), Counter()
    for w, tour in zip(EDIT, tours, strict=True):
        for s in tour:
            key = tuple(s[i] for i in peers), d[c][s[c]]
            base[key] += 1
            change[key] += w
    assert sum(base.values()) == N
    for t in {t for t, _ in base}:
        choices = [v for v, i in zip(peers, t, strict=True) if d[v][i] != c]
        assert choices and len({base[t, v] for v in choices}) == 1
        assert sum(base[t, v] for v in choices) == sum(base[t, v] for v in peers)
    assert sum(change.values()) == 0
    if c == 0:
        assert not any(change.values())
    else:
        assert sum(Fraction(change[k] ** 2, 18 * n) for k, n in base.items()) < 1


def read(chart, archive):
    G["R"]["work"](chart)
    doors, slots = G["R"]["contacts"](chart)
    d = [[v if v < 12 else -1 for v in row] for row in doors]
    initial = tuple(
        next(v for v in reversed(bytes.fromhex(w)) if v < 3) for w in chart["words"]
    )
    tours, primers, branches = [], [], []
    seen = set()
    for j, a, b in LABELS:
        prime, *runs = archive[chart["level"], j, a, b]
        start, _ = P["replay"](
            d,
            slots,
            initial,
            [7] * j + [4] * a + [10] * b,
            list(map(bytes.fromhex, prime)),
        )
        assert len(runs) == 4 and all(row == runs[0] for row in runs)
        final, tour = P["replay"](
            d, slots, start, [1] * 865, list(map(bytes.fromhex, runs[0]))
        )
        assert final == start and len(set(tour)) == 865 and not seen.intersection(tour)
        seen.update(tour)
        tours.append(tour)
        primers.append(prime)
        branches.append(tuple((prime[u], runs[0][u]) for u in BRANCH))
    assert len(seen) == N and len(set(branches)) == 42
    first, second = [LABELS.index(v) for v in ((0, 0, 0), (0, 1, 0))]
    assert branches[first] == branches[second]
    marks = [sum(d[8][s[8]] == 3 for s in tours[i]) for i in (first, second)]
    assert marks == ([211, 214] if chart["level"] == 2 else [232, 229])
    fixed = bins(branches)
    for u, v in combinations(range(12), 2):
        fixed += bins([(p[u], p[v]) for p in primers])
    hists = [Counter((s[0], s[1], s[2], s[3]) for s in tour) for tour in tours]
    fixed += [[h[k] for h in hists] for k in set().union(*hists)]
    balances = G["balances"](d, tours)
    assert all(sum(row) == 0 for row in balances)
    fixed += balances
    for c in (0, 3):
        bounds(d, tours, c)
    _, z = G["centres"](d, tours)
    assert [sum(row) for row in z] == [9 * n for n in G["TARGET"]]
    fixed += [z[6], z[13]]
    assert all(dot(row) == 0 for row in fixed)
    histogram = [[sum(s[6] == v for s in tour) for tour in tours] for v in range(3)]
    assert all(dot(row) == 0 for row in histogram)
    # Additional held readings at Y. The registered difference moves only
    # the door at 8 pointing to Y, with the exit at 8 compensating.
    for v in (0, 3, 6, 8):
        for i, payee in enumerate(d[v]):
            row = [sum(s[v] == i for s in tour) for tour in tours]
            assert dot(row) == (
                42 * (int(payee == 3) - int(payee == -1)) if v == 8 else 0
            )
    q = [sum(t) for t in zip(*z[10:13], strict=True)]
    assert dot(q) == 42
    print(
        chart["level"],
        "42 more cuts with last payment from",
        chart["sites"][8],
        "to",
        chart["sites"][3],
    )
    return fixed, histogram, q, histogram[d[6].index(3)]


def main():
    base = (P["THREE"] / "books.json.gz").read_bytes()
    raw = decompress((HERE / "four_cycles.gz").read_bytes())
    assert (
        sha256(base).hexdigest()
        == "4645899efee68908c465c866411e183e7ccc843b5b8af90556201440b6e9986d"
    )
    assert (
        sha256(raw).hexdigest()
        == "2ec18911ea03ee5f65a0322fa38a65bc95ee36dbc84ec91b715b34c7fde8efcc"
    )
    rows = json.loads(raw)
    archive = {tuple(row[:4]): row[4:] for row in rows}
    assert len(rows) == len(archive) == 252
    assert max(map(abs, EDIT)) == 17 and sum(EDIT) == 0
    fixed = []
    for i, j in combinations(range(3), 2):
        fixed += bins([(u[i], u[j]) for u in LABELS])
    assert all(dot(row) == 0 for row in fixed)
    hist, q, directed = [], [], []
    for level in (2, 202):
        chart = next(
            r
            for r in json.loads(decompress(base))
            if r["kind"] == "work" and r["level"] == level and not r["priority"]
        )
        extra, h, s, to_y = read(chart, archive)
        directed.append(to_y)
        fixed += extra
        hist += h
        q.append(s)
    diff = [x - y for x, y in zip(*q, strict=True)]
    assert rank(fixed) == 98 and rank(fixed + q) == 100
    relation = [5 * x + 2 * y for x, y in zip(diff, directed[0], strict=True)]
    assert rank(fixed + [directed[1], relation]) == 98
    assert rank(fixed + hist) == rank(fixed + [directed[0]]) == 99
    print("One registered bit at Y determines both slopes under the full controls.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
