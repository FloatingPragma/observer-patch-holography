"""Euler prediction from completed bids and the first five transfers or fewer."""

from collections import Counter
from fractions import Fraction
from gzip import decompress
from hashlib import sha256
from itertools import pairwise
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parents[1]
X = run_path(str(HERE / "read.py"))
D = X["DOORS"]
S = range(38)
ARCS = {(u, v) for u in S for v in D[u] if v != 38}
assert len(ARCS) == 108 and all((y, x) in ARCS for x, y in ARCS)


def predict(h):
    # Look only at the pre-flight hands. Follow at most five prefix arcs.
    h = h.copy()
    prefix = [26]
    for j in range(6):
        root = prefix[-1]
        last = {}
        for x in S:
            cycle = D[x][h[x] :] + D[x][: h[x]]
            order = cycle[: 3 - int(38 in cycle)]
            if 38 in order:
                break
            last[x] = order[-1]
        else:
            seen = {root}
            for x in S:
                path = set()
                while x not in seen and x not in path:
                    path.add(x)
                    x = last[x]
                if x not in seen:
                    break
                seen.update(path)
            else:
                return prefix
        if j == 5:
            break
        v = D[root][h[root]]
        if v == 38:
            break
        prefix.append(v)
        h[root] = (h[root] + 1) % 3
    return None


def compare(seed, z, p):
    line = z[p:]
    length = {519: 14, 1744: 10}[seed]
    assert line[108:-1] == line[: length + 1] and line[-1] == 38 != line[length + 1]
    stars = [{x, *D[x]} for x in (13, 16)]
    assert stars[0].isdisjoint(stars[1])
    # A walk using the measured one-step frequencies. Its two-step
    # prediction counts paths through each possible intermediate station.
    forecast = [
        sum(
            Fraction(
                len(a.intersection(row)) * len(b.intersection(row)), 3 - int(38 in row)
            )
            for row in D
        )
        for a in stars
        for b in stars
    ]
    assert forecast == [Fraction(37, 6), 0, 0, Fraction(37, 6)]
    label = [int(x in stars[0]) + 2 * int(x in stars[1]) for x in line[:-1]]
    # Measure every shift without wrapping the archive.
    for n in range(1, length + 2):

        def windows(s):
            return Counter(tuple(label[j + s : j + s + n]) for j in range(108))

        expected = windows(0)
        for s in range(1, length + 2 - n):
            assert windows(s) == expected
    K = []
    for k in range(4):
        counts = Counter((label[i], label[i + k]) for i in range(108))
        K.append(tuple(counts[a, b] for a in (1, 2) for b in (1, 2)))
    assert K[:2] == [(12, 0, 0, 12), (6, 0, 0, 6)]
    assert (
        K[2:]
        == {519: [(5, 0, 0, 3), (3, 0, 2, 0)], 1744: [(5, 0, 0, 5), (2, 0, 2, 3)]}[seed]
    )
    # Odd reflection with weights (-2,3). Its symmetric part must be PSD.
    a, b, c, d = (4 * x - 12 * y + 9 * w for x, y, w in zip(*K[1:]))
    assert a < 0 and 4 * a * d > (b + c) ** 2
    assert z[p] == z[p + 108] and z[p + 108 + length] in range(32, 38)
    assert [line[1:109].count(x) for x in (13, 16)] == [3, 3]
    print(
        seed,
        "root, prefix",
        z[: p + 1],
        "moments",
        K,
        "odd reflection",
        a,
        (b + c) // 2,
        d,
    )


def audit():
    raw = decompress((HERE / "two.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "35e2fb7e0c7be86fed4d5c36f8bb280885b4b5b0d345cee66c6cf11f7a16927e"
    )
    successes = []
    shared = set(range(32))
    trials = 0
    for seed, books, cases, records in json.loads(raw):
        if not cases:
            continue
        slots, h, lane = X["initial"](seed, 0, books)
        data = {tuple(t): (paid, z) for t, paid, (z,) in records}

        def read(t):
            paid, z = data[t]
            start = X["trace"](h, slots, lane, [(u,) for u in t], paid)
            prefix = predict(start)
            _, [(_, page)], [path] = X["RUN"](D, slots, start, [26])
            assert page == z
            counts = Counter(
                int(u)
                for x in paid + [z]
                for u, w in x.items()
                for op in bytes.fromhex(w)
                if op >= 251
            )
            return prefix, path, counts

        for a, b in cases:
            for t in ((), (a,), (b,), (a, a), (b, b), (a, b)):
                trials += 1
                prefix, z, _ = read(t)
                found = next(
                    (
                        i
                        for i in range(len(z) - 108)
                        if len(set(pairwise(z[i : i + 109])) & ARCS) == 108
                    ),
                    None,
                )
                assert (len(prefix) - 1 if prefix else None) == found
                if prefix is None:
                    continue
                assert t == (a, b) and prefix == z[: len(prefix)]
                assert data[a, b][1] == data[b, a][1]
                assert read((b, a))[:2] == (prefix, z)
                compare(seed, z, found)
                controls = [read(t0)[2] for t0 in ((), (a,), (b,), (a, a), (b, b))]
                cheap = [read((v,))[2] for v in S]
                bill = [sum(c.values()) for c in controls]
                peak = max(sum(c.values()) for c in cheap)
                eligible = {
                    x for x in range(32) if max(c[x] for c in controls + cheap) < 3
                }
                assert all(z[1:].count(x) >= 3 for x in eligible)
                shared &= eligible
                print(seed, "independent third arrivals", sorted(eligible))
                assert max(*bill, peak) < 108
                successes.append((seed, t, bill, peak))
    print(trials, successes)
    assert shared == {10, 12, 15, 16, 18, 27, 31}
    assert trials == 684 and successes == [
        (519, (33, 34), [47, 50, 47, 52, 61], 85),
        (1744, (34, 37), [38, 65, 38, 65, 42], 77),
    ]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    audit()
