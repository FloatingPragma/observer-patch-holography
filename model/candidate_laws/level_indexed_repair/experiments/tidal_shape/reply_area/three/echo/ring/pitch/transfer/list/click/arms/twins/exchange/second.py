"""Signed position response, role-reversed control and alternative registration."""

from collections import defaultdict, Counter
from itertools import groupby
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
K = run_path(str(HERE / "check.py"))
C, P, D, IDS, PAIRS, outside, read = (
    K[k] for k in ("C", "P", "D", "IDS", "PAIRS", "outside", "read")
)
SHA = "7248ea3d02a427ef5c0e6f5d89020bf0ea711b85f2b812d93100532904ad6104"


def tags(pr, records):
    from collections import deque

    slots = P["slots"](pr)
    mem = [[0] * 8 for _ in IDS]
    send = defaultdict(deque)
    hist = [[] for u in IDS]
    pos = [0] * 8
    while True:
        old = sum(pos)
        for i, u in enumerate(IDS):
            book = records[i]
            while pos[i] < len(book):
                code = book[pos[i]]
                if code < 3:
                    v = P["NEAR"][i][code]
                    if v != 42:
                        send[u, v].append(mem[i][:])
                else:
                    q = send[slots[u][code - 3], u]
                    if not q:
                        break
                    mem[i] = list(map(max, mem[i], q.popleft()))
                    mem[i][i] += 1
                    hist[i].append(tuple(mem[i]))
                pos[i] += 1
        if sum(pos) == old:
            break
    assert not any(send.values()) and list(map(len, records)) == pos
    return hist


def position(pr, pair, b, start):
    _, _, relay, other, _, sponsor = outside(pair)
    slots = P["slots"](pr)[relay]
    f, u, v = (3 + slots.index(x) for x in (sponsor, pair[1], other))
    groups = groupby(b[IDS.index(relay)], lambda x: x >= 3)
    rows = []
    for flag, a in groups:
        a = tuple(a)
        assert flag and a.count(f) == 1
        out, y = next(groups, (False, ()))
        assert not out
        rows.append((a.count(u), a.count(v), len(tuple(y))))
    assert len(rows) == 160
    x = rows[start : start + 20]
    assert x == x[:4] * 5
    a, b, c = zip(*x, strict=True)
    assert sum(a[:4]) == sum(b[:4]) == 1
    return (
        a.index(1),
        b.index(1),
        sum(x + y >= 4 for x, y in zip(c[:16], c[1:17], strict=True)),
    )


def marks(hist, u, v):
    return [a[IDS.index(v)] for a in hist[IDS.index(u)]]


def check():
    buf = decompress((HERE / "pulse.json.gz").read_bytes())
    assert sha256(buf).hexdigest() == SHA
    records = {}
    for pr, pair, h, first, u, r, m, at, raw, f in json.loads(buf):
        pair = tuple(pair)
        h = tuple(h)
        key = pr, pair, h, first
        home, near, far, _, _, other = outside(pair)
        pay = home if r == near else other
        b = tuple(map(bytes.fromhex, raw))
        assert (b, at) == C["simulate"](
            h, pair, (u,), m, pr, first=first, relay=r, payer=pay
        )
        if m:
            assert f == C["reports"](pr, b)
        else:
            assert f == [marks(tags(pr, b), v, w) for v, w in ((8, 23), (23, 8))]
        label = key, u, r, m
        assert label not in records
        records[label] = b, f, at
    assert len(records) == 360

    leakage = Counter()
    for key in D["singles"]():
        pr, pair, h, first = key
        home, near, far, _, _, other = outside(pair)
        histories = [tags(pr, records[key, u, 0, 0][0]) for u in pair]
        differing = [
            (u, v)
            for u in outside(pair)
            for v in outside(pair)
            if u % 2 != v % 2 and marks(histories[0], u, v) != marks(histories[1], u, v)
        ]
        revealed = (pair == PAIRS[0]) == pr
        assert differing == ([(far, near)] if revealed else [])
        if revealed:
            x, y = [marks(hist, far, near) for hist in histories]
            leak = next(
                i + 1 for i, (s, t) in enumerate(zip(x, y, strict=True)) if s != t
            )
            leakage[far, leak] += 1
        for m in range(64, 68):
            (a, f, s), (b, g, t) = [records[key, u, far, m] for u in pair]
            assert s == t and a[0] == b[0] and a[7] == b[7]
            x = read(pair, a, f, 104)
            y = read(pair, b, g, 104)
            assert x[:2] == y[:2] and x[2] == (6, 6) and y[2] == (8, 10)
            p, _, _ = position(pr, pair, a, 40)
            assert position(pr, pair, a, 40) == position(pr, pair, b, 40) == (p, p, 8)
            assert position(pr, pair, a, 104) == (p, (p - 1) % 4, 4)
            assert position(pr, pair, b, 104) == ((p - 1) % 4, (p - 1) % 4, 8)
            (a, f, _), (b, g, _) = [records[key, u, near, m] for u in pair]
            assert a[IDS.index(home)] != b[IDS.index(home)]
            assert read(pair, a, f, 104)[2] == (8, 10) and read(pair, b, g, 104)[2] == (
                7,
                8,
            )
    assert leakage == {
        (8, 5): 1,
        (8, 6): 2,
        (8, 7): 2,
        (23, 6): 1,
        (23, 7): 2,
        (23, 8): 2,
    }
    print("80 far and 80 near comparisons. Earliest alternate marks", leakage)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
