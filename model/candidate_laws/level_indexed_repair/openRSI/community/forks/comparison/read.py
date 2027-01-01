"""Compare local books at 134 and 129 on the original and relocated releases."""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from math import gcd, lcm
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))
P = A["P"]
DIGEST = {
    37: "ead5ba4d1d08975680a06f8b389942ce4542fa40afa8316f0c7d027bc86383dc",
    96: "1ae3699ddc6894076f9e29244cdd758898111d5999a34c48ba73d61c364f71cb",
    56: "18daf728d38462942a7e2850d99136e5fb425eb18efa4a0bc4c8e89651499d48",
}
# Entrances observed, receipts at 134 in the cycle, maximum lengths, optimal errors on a cyclic clock.
EXPECTED = {
    38: (21960, 576, (13, 9), 8244),
    37: (21299, 192, (12, 3), 8304),
    64: (882388, 155664, (16, 19), 360703),
    96: (882388, 155664, (15, 9), 371599),
    56: (851915, 3312, (19, 3), 382041),
}


def archive(path, digest):
    raw = decompress(path.read_bytes())
    assert sha256(raw).hexdigest() == digest
    return json.loads(raw)


def records():
    originals = archive(HERE.parent / "price.gz", P["DIGEST"])
    for case, row in zip(P["CASES"], originals, strict=True):
        yield case, row, P["OFFERS"]
    for u, digest in DIGEST.items():
        case = A["case"](u)
        (row,) = archive(HERE / f"root_{u}.gz", digest)
        yield case, row, {case[2]: A["BUYS"][u]}


def replay(case, row, offers):
    core, feed, n, amount = case
    root = core[0]
    entered, period, bounds, errors = EXPECTED[root]
    assert (row["core"], row["feed"], row["budget"]) == (core, feed, amount)
    ids = core + feed
    g = dict(zip(ids, row["near"], strict=True))
    inc = dict(zip(ids, row["inlet"], strict=True))
    assert g[129] == [64, 134, 96] and g[134] == [136, 136, 129]
    assert sum(int(v != 136) for u in ids for v in g[u]) == 2 * (len(ids) - 1)
    for u in ids:
        assert len(g[u]) == 3
        assert sorted(v for v in inc[u] if v != -1) == sorted(
            v for v in g[u] if v != 136
        )
        assert all(u in g[v] and (u - v) % 2 for v in g[u] if v != 136)
    for i, v in enumerate(feed):
        assert set(g[v]) == {
            136,
            root if not i else feed[i - 1],
            feed[i + 1] if i < 3 else 136,
        }
    graph = {u: tuple(v if v in core else 136 for v in g[u]) for u in core}
    (size, _, cycles), _ = P["FORK"]["periods"](graph, root)
    assert (size, cycles) == (n, 1)
    assert P["length"](g, root, feed[0]) == bounds and max(bounds) <= 23
    # The direct paid response uses every feeder payment into the core.
    work = P["bought"](row, g, inc, n, offers)
    centre = work[0]
    probabilities = [centre[0] - x for x in centre[1:]]
    assert centre[0] == F(552, 1049) and probabilities[1] == F(368, 1049)
    gram = [
        [centre[0] + work[i][j] - work[i][0] - work[0][j] for j in (1, 2, 3)]
        for i in (1, 2, 3)
    ]
    for i, j in product(range(3), repeat=2):
        assert centre[0] * (int(i == j) - gram[i][j]) == probabilities[i] * (
            int(i == j) - probabilities[j]
        )
    (a, b, c), (_, d, e), (_, _, f) = gram
    volume = a * d * f + 2 * b * c * e - a * e * e - d * c * c - f * b * b
    q = a * d - b * b + a * f - c * c + d * f - e * e
    assert volume == F(141, 1049)
    assert q == (F(911, 1049) if n == 16784 else F(335221, 386032))
    # Reconstruct only by matching earlier signed payments at each inlet.
    books = {u: bytes.fromhex(w) for u, w in zip(core, row["books"], strict=True)}
    at = dict.fromkeys(core, 0)
    hand = dict(zip(ids, row["first"], strict=True))
    first = hand[134]
    shadow = bytes(
        [
            3 + inc[134].index(129),
            first,
            3 + inc[134].index(129),
            (first + 1) % 3,
            3 + inc[134].index(129),
            (first + 2) % 3,
        ]
    )
    assert books[134] == (shadow * (len(books[134]) // 6 + 1))[: len(books[134])]
    burn = 16384 if root == 56 else 4096
    grid = []
    first_visit = {}
    census = Counter()
    parent = 64 if root == 64 else 96
    children = {64, 134, 96} - {parent}
    witness = []
    prev, previous_yes = -1, False
    for j in range(entered):
        if j == burn:
            assert all(at.values())
            state = hand.copy()
            assert all(
                v not in at or g[v][hand[v] - 1] != u
                for u in core
                if (v := g[u][hand[u] - 1]) in at
            )
            initial = at[134] // 2
            grid = [[0] * 3 for _ in range(period + 1)]
        if j == burn + n:
            assert hand == state and at[134] // 2 == initial + period
        if burn <= j < burn + n:
            k = books[129][at[129] - 1]
            t = at[129]
            recent = {inc[129][x - 3] for x in books[129][t - 4 : t : 2]}
            for v in children:
                assert (v in recent) == (g[v][books[v][at[v] - 1]] == 129)
            parent_yes = g[parent][books[parent][at[parent] - 1]] == 129
            if prev == t and parent_yes != previous_yes:
                witness.append((j - 1, t // 2, at[134] // 2))
            prev, previous_yes = t, parent_yes
            grid[at[134] // 2 - initial][k] += 1
            census[
                k, books[64][at[64] - 1], books[134][at[134] - 1], books[96][at[96] - 1]
            ] += 1
        src, u = feed[0], root
        while u in at:
            t = at[u]
            if not t:
                first_visit[u] = j + 1
            r, w = books[u][t : t + 2]
            assert r == 3 + inc[u].index(src) and w == hand[u]
            at[u] += 2
            hand[u] = (w + 1) % 3
            src, u = u, g[u][w]
        assert u in (136, feed[0])
    if root == 56:
        assert first_visit[24] == 10512
    assert entered > burn + n and all(at[u] == len(books[u]) for u in core)
    assert len(witness) == {38: 744, 37: 248, 64: 199797, 96: 199796, 56: 4251}[root]
    print(
        "Changed parent reports with identical local prefix",
        root,
        len(witness),
        witness[0],
    )
    seq = [tuple(w) for w in grid if sum(w)]
    grid[0] = [x + y for x, y in zip(grid[0], grid.pop(), strict=True)]
    cyclic = list(map(tuple, grid))
    assert all(map(sum, cyclic))
    assert sum(sum(w) - max(w) for w in cyclic) == errors
    assert [sum(x) for x in zip(*cyclic, strict=True)] == [n * t for t in probabilities]
    leaf = Counter()
    for (k, x, y, z), count in census.items():
        leaf[y, k] += count
    for i, w in enumerate(cyclic):
        if (first + initial + i - 1) % 3 == 2:
            assert w[1] == 0
    for k, p in enumerate(probabilities):
        assert leaf[2, k] == (0 if k == 1 else n * p / 3)
        assert leaf[0, k] == leaf[1, k] == n * p / (2 if k == 1 else 3)
    return graph, work, census, seq, cyclic, initial


def fold(rows, d, offset=0):
    # Group the original counts over d successive turns of the cyclic experiment.
    # Each residue in the implied class then has the same conditional distribution.
    m = gcd(len(rows), d)
    table = [[0] * 3 for _ in range(m)]
    for i, (a, b, c) in enumerate(rows, offset):
        t = table[i % m]
        t[0] += a
        t[1] += b
        t[2] += c
    return [tuple(w) for w in table]


def log_form(rows):
    out = Counter()
    for w in rows:
        out[sum(w)] += sum(w)
        for n in w:
            if n:
                out[n] -= n
    return out


@lru_cache(None)
def logarithm(n):
    k = n.bit_length() - 1
    a, b = P["log_bounds"](F(n, 2**k))
    u, v = P["log_bounds"](F(2))
    return a + k * u, b + k * v


def entropy(rows):
    n = sum(map(sum, rows))
    low = high = F(0)
    for x, t in log_form(rows).items():
        a, b = logarithm(x)
        low += t * (a if t > 0 else b)
        high += t * (b if t > 0 else a)
    return low / n, high / n


def check():
    visit = run_path(str(HERE.parent.parent / "paired" / "feeder.py"))["visit"]
    for q in product((-1, 1), repeat=3):
        assert visit(q) in (270, 284, 292)
    records_by_root = {}
    for case, row, offers in records():
        records_by_root[case[0][0]] = replay(case, row, offers)
    for x, y in [(38, 37), (64, 96), (64, 56)]:
        assert records_by_root[x][:3] == records_by_root[y][:3]
    groups = {u: r[-2] for u, r in records_by_root.items()}
    assert log_form(groups[64]) == log_form(groups[96])
    assert (
        sum(sum(w) - max(w) for w in groups[96])
        - sum(sum(w) - max(w) for w in groups[64])
        == 10896
    )
    assert (
        entropy(groups[64])[1]
        < entropy(groups[38])[0]
        < entropy(groups[38])[1]
        < entropy(groups[56])[0]
    )
    assert (
        entropy(records_by_root[64][3])[1]
        < entropy(records_by_root[38][3])[0]
        < entropy(records_by_root[38][3])[1]
        < entropy(records_by_root[56][3])[0]
    )
    for u, (_, _, _, seq, cyc, start) in records_by_root.items():
        print(u, len(cyc), start, len(set(cyc)), sum(sum(x) - max(x) for x in seq))
        for label, t in (
            ("Prefix", seq),
            ("Cycle", cyc),
            ("Three", fold(cyc, 3)),
            ("None", fold(cyc, 1)),
        ):
            P["show"](label, entropy(t))
    assert (614, 0, 597) in fold(groups[38], 9)
    assert (5328, 5760, 5337) in fold(groups[64], 47)
    for k, a, b in [(2, {125304}, {123648, 126960}), (23, {10896}, {9936, 11040})]:
        assert {w[0] for w in fold(groups[64], k)} == a
        assert {w[0] for w in fold(groups[96], k)} == b

    def rotated(w):
        t = fold(groups[w], 9, records_by_root[w][-1])
        return t

    assert rotated(64) == rotated(96) == rotated(56)
    assert lcm(*(len(t) for t in groups.values())) == 2**6 * 3**2 * 23 * 47
    for u, v in ((38, 37), (64, 96), (64, 56)):

        def aligned(w):
            return fold(groups[w], 3, records_by_root[w][-1])

        assert aligned(u) == aligned(v)
    for m, u, v in ((2, 64, 96), (9, 38, 37), (23, 64, 96), (47, 64, 56)):
        a, b = fold(groups[u], m), fold(groups[v], m)

        def directions(rows):
            return {tuple(F(t, sum(r)) for t in r) for r in rows}

        assert directions(a) != directions(b)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
