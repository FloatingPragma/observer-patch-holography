"""Recover 0's book from three leaves, including the exceptional funding ranges."""

from collections import Counter, defaultdict
from hashlib import sha256
from itertools import combinations
import gzip
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
D = run_path(str(HERE / "pulse.py"))
A, S, L, R, M, P = (D[x] for x in ("A", "S", "L", "R", "M", "P"))
OUT = HERE / "receivers.json.gz"
DIGEST = "bea6544ac2e82e3bdcf14bc575773d7ef86d77ebbc8e034f1b619012344d93e1"
DOSES = (5, 15, 18)


def synth(c, s, n, j):
    masks = {u: int(u == c) for u in A}
    books = {u: [] for u in A}
    for b in D["window"](c, n, j):
        src = None
        for u, k in R[s, b][0]:
            if src is not None:
                books[u].append(8 * masks[src] + 3 + P["incoming"][str(u)].index(src))
                masks[u] |= masks[src]
            books[u].append(8 * masks[u] + k)
            src = u
        s = M[s][b]
    return tuple(bytes(books[u]).hex() for u in A)


def report(raw):
    # Read the grant door using only 0's own entries. Its first labelled
    # receipt identifies the source without advance disclosure.
    direction = None
    pending = False
    source = None
    grant = None
    issues = []
    for x in bytes.fromhex(raw):
        val = x % 8
        if val >= 3:
            if x >= 8 and source is None:
                source = P["incoming"]["0"][val - 3]
            pending = True
        else:
            if not pending:
                assert grant is None
                grant = len(issues)
                direction = P["doors"]["0"][val]
            issues.append(P["doors"]["0"][val])
            pending = False
    assert grant is not None
    if source is None:
        return direction, False, None, len(issues), grant
    post = source not in issues[grant:]
    return direction, post, source, len(issues), grant


def coded(raw, n):
    u, post, c, m, k = report(raw)
    if n in range(5, 12):
        post = post and u == D["roles"](c)[0]
    elif n not in range(13, 18):
        post = False
    return (3 + D["roles"](c).index(u)) if post else L.index(u)


def group(rows):
    groups = defaultdict(set)
    for row in rows:
        groups[row[1:]].add(row[0])
    return groups


def finite():
    for n in range(1, 19):
        capacity = 2 if n <= 2 else 4 if 5 <= n <= 11 else 5 if 13 <= n <= 17 else 3
        codes = defaultdict(set)
        g = defaultdict(set)
        for c, s, _, j in D["programs"]((n,)):
            row = synth(c, s, n, j)
            v = row[0]
            u, post, source, m, k = report(v)
            assert source == c or (source is None and n < 3)
            assert (
                sum(sum((z % 8) >= 3 for z in bytes.fromhex(w)) for w in row[1:]) == m
            )
            code = k % 2 if n <= 2 else coded(v, n)
            codes[0].add(code)
            g[row[1:]].add((v, code, u, k))
        assert max(map(len, g.values())) == capacity
        assert max(map(len, codes.values())) <= capacity
        for vals in g.values():
            assert len({x[1] for x in vals}) == len(vals)

        def errors(i):
            return sum(len({x[i] for x in vals}) < len(vals) for vals in g.values())

        assert (
            errors(2)
            == (0, 0, 0, 0, 3, 12, 21, 12, 6, 6, 3, 0, 6, 21, 36, 21, 6, 0)[n - 1]
        )
        assert (
            errors(3)
            == (0, 0, 3, 12, 24, 21, 18, 9, 6, 6, 3, 0, 0, 0, 0, 0, 0, 0)[n - 1]
        )
    rows = [synth(65, (0, 2, 2, 0), 6, j) for j in (1, 3, 6)]
    assert len(group(rows)) == 1 and len({x[0] for x in rows}) == 3
    assert [report(x[0])[4] for x in rows] == [3, 4, 5]
    assert all(all(bytes.fromhex(w)[-1] >= 8 for w in row) for row in rows)
    goals = []
    for j in (1, 3, 6):
        opening = (0, 2, 2, 0)
        for u in D["window"](65, 6, j):
            opening = M[opening][u]
        goals.append(opening)
    assert len(set(goals)) == 1
    print(
        "Finite decoder, largest indistinguishable sets and common continuation checked."
    )


def endpoint(obs):
    for choices, bins, miss in (((0, 3), 276, 0), (range(4), 399, 30)):
        records = []
        hidden = defaultdict(set)
        for c in L:
            for s in S:
                for j in choices:
                    h, _, _, row, _ = obs[c, s, 3, j]
                    records.append(row)
                    hidden[row[1:]].add(D["D"]["totals"](h)[3])
        assert len(hidden) == bins and sum(len(v) > 1 for v in hidden.values()) == miss
        if miss:
            assert len(set(records)) == 432 and Counter(
                map(len, group(records).values())
            ) == {1: 369, 2: 27, 3: 3}
            continue
        assert len(set(records)) == bins
        for i, j in combinations((1, 2, 3), 2):
            assert len({(row[i], row[j]) for row in records}) == 159
        assert (
            len(
                {
                    tuple(bytes(z % 8 for z in bytes.fromhex(w)) for w in row[1:])
                    for row in records
                }
            )
            == 237
        )
        for size in range(1, 5):
            for subset in combinations(A, size):

                def sub(c, s, j):
                    return tuple(obs[c, s, 3, j][3][A.index(h)] for h in subset)

                weights = Counter(sub(c, s, j) for c in L for s in S for j in choices)
                pairs = Counter(
                    (weights[sub(c, s, 0)], weights[sub(c, s, 3)])
                    for c in L
                    for s in S
                    if D["gate"](c, s) and sub(c, s, 0) != sub(c, s, 3)
                )
                if 0 in subset or size == 3:
                    assert all(a == b for a, b in pairs)
                elif size == 1:
                    assert pairs == {(12, 32): 4, (12, 52): 4}
                else:
                    assert pairs == {(2, 2): 10, (2, 3): 2, (2, 4): 2, (2, 5): 2}
    print("Three leaves identify all 276 endpoint records. All 15 groups checked.")


def check():
    raw = gzip.decompress(OUT.read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    if sys.argv[1:]:
        assert D["acquire"](DOSES) == raw
    more = D["inspect"](raw, DOSES)
    base = gzip.decompress(D["OUT"].read_bytes())
    assert sha256(base).hexdigest() == D["DIGEST"]
    first = D["inspect"](base)
    for key, value in (first | more).items():
        assert synth(*key) == value[3]
    assert len(first) == 2268 and len(more) == 6642
    endpoint(first)
    finite()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--acquire"]):
        raise SystemExit(
            "Use assertions. Add --acquire to repeat the 5, 15 and 18 grant experiments."
        )
    check()
