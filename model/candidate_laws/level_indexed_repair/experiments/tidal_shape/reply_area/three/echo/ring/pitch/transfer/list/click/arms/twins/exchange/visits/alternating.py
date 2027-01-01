"""Two local timing comparisons with arbitrary clock origins."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import accumulate, groupby
from pathlib import Path
from runpy import run_path
import json

HERE = Path(__file__).resolve().parent
E = run_path(str(HERE / "earlier.py"))
D = E["D"]
IDS = E["IDS"]
J = run_path(str(HERE.parent / "spacing.py"))
PATHS = ((19, 8, 21, 38, 23, 40), (19, 8, 3, 10, 23, 40))


def dates(b, paid, pr, first):
    """Independent construction for 160-turn books. Issue time is x+a*d."""
    order, outgoing, _ = J["topology"](b, paid)
    offset = list(accumulate(map(len, b), initial=0))
    x = [0] * offset[-1]
    a = [0] * len(x)
    pins = {}
    for v, incoming in enumerate(paid):
        for _, u, s in incoming:
            a[offset[u] + s] = -int(v not in (1, 4))
    for f, v in ((0, 1), (7, 4)):
        lead = (2000 + 2000 * pr - 6000 * (first == 19)) if f else 0
        # Date each group by the working payment, through door 2.
        working = [18000 - lead + 6000 * n for n in range(160)]
        issues = [j for j, t in enumerate(b[f]) if t < 3]
        assert len(issues) == 3 * len(working)
        for n, t in enumerate(working):
            block = issues[3 * n : 3 * n + 3]
            anchor = next(j for j in block if b[f][j] == 2)
            for j in block:
                pins[offset[f] + j] = t + (j - anchor) * 250
        for r, u, s in paid[f]:
            assert u == v
            n = sum(j < r for j in issues)
            assert n > 0 and n % 3 == 0
            t = working[n // 3 - 1]
            pins[offset[v] + s] = t + 3000
        chunks = [
            list(rows)
            for incoming, rows in groupby(range(len(b[v])), lambda j: b[v][j] >= 3)
            if not incoming
        ]
        assert len(chunks) in (159, 160)
        for t, block in zip(working, chunks):
            before = (-b[v][block[0]]) % 3
            for j, s in enumerate(block):
                day = t + 3000 + 250 * (j - before)
                assert pins.setdefault(offset[v] + s, day) == day
    for i in order:
        if i in pins:
            assert x[i] <= pins[i]
            x[i] = pins[i]
        for j, step in outgoing[i]:
            m = step + a[i] - a[j]
            x[j] = max(x[j], x[i] + 1 + max(100 * m, 200 * m))
    for d in (100, 200):
        t = [
            [x[i] + a[i] * d for i in range(lo, hi)]
            for lo, hi in zip(offset, offset[1:])
        ]
        for v, row in enumerate(t):
            for r, u, s in paid[v]:
                row[r] = t[u][s] + d
            assert all(p < q for p, q in zip(row, row[1:]))
            assert all(row[r] - t[u][s] == d for r, u, s in paid[v])
        yield t


def read(t, paid, path, ordinal):
    # Read first, or later, matching payments on each directed link.
    chain = [[] for _ in path]
    for j, (u, v) in enumerate(zip(path, path[1:])):
        u, v = IDS.index(u), IDS.index(v)
        i, k = (j, j + 1) if not j % 2 else (j + 1, j)
        if j % 2:
            u, v = v, u
        s, r = [(s, r) for r, w, s in paid[v] if w == u][ordinal - 1]
        chain[i].append(t[u][s])
        chain[k].append(t[v][r])
    return chain[0][0], chain[-1][0], [y - x for x, y in chain[1:-1]]


def observations(t, paid, path, ordinal):
    sent19, received40, left = read(t, paid, path, ordinal)
    sent40, received19, right = read(t, paid, path[::-1], ordinal)
    return ((received19 - sent19) + (received40 - sent40), *left, *right)


def segments(b, paid, f, v):
    contact = [(s, r) for r, w, s in paid[v] if w == f]
    return [
        (b[f][i + 1 : j + 1], b[v][r + 1 : t + 1])
        for (i, r), (j, t) in zip(contact, contact[1:])
    ]


def extra_receipt(words):
    seen = set(words)
    return any(
        (p, q[:j] + q[j + 1 :]) in seen
        for p, q in seen
        for j, c in enumerate(q)
        if c >= 3
    )


def check():
    raw = decompress((HERE / "one.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "3ca0675c9e330f70d6e72447247088206da092379b8585283078a6ed1123def7"
    )
    records = Counter()
    controls = Counter()
    for pr, pair, h, first, src, dose, m, cut, words, _ in json.loads(raw):
        b = tuple(map(bytes.fromhex, words))
        paid = D["routes"](pr, b)
        for f, v in ((0, 1), (7, 4)):
            words_ = segments(b, paid, f, v)
            controls[IDS[f]] += int(extra_receipt(words_))
            if (
                not pr
                and h == [0, 0, 0, 2, 0, 1, 0, 1]
                and src == 21
                and first == 40
                and m == 60
                and not f
            ):
                assert words_[2] == (bytes([0, 1, 2]), bytes([2, 3, 4]))
                assert words_[4] == (bytes([0, 1, 2]), bytes([2, 4]))
                controls["example"] += 1
        t, z = dates(b, paid, pr, first)
        for i, row in enumerate(b):
            # Every receipt interval stays fixed, as do all relay issue intervals.
            assert len({z[i][j] - t[i][j] for j, c in enumerate(row) if c >= 3}) == 1
            if i in (0, 7, 1, 4):
                assert len({z[i][j] - t[i][j] for j, c in enumerate(row) if c < 3}) == 1
        for path in PATHS:
            for ordinal in (1, 7, 19):
                a = observations(t, paid, path, ordinal)
                c = observations(z, paid, path, ordinal)
                assert a[0] - sum(a[1:]) == 200
                assert c[0] - sum(c[1:]) == 400
                assert tuple(y - x for x, y in zip(a, c)) == (
                    0,
                    0,
                    -100,
                    0,
                    0,
                    0,
                    -100,
                    0,
                    0,
                )
                shifted = (
                    [[q + 5071 * i for q in row] for i, row in enumerate(t)]
                    if ordinal == 1
                    else None
                )
                if shifted:
                    assert a == observations(shifted, paid, path, ordinal)
                if not records:
                    print(path, ordinal, a, c)
                records[ordinal] += 1
    print(records, controls)
    assert controls == {19: 160, 40: 60, "example": 2}
    assert records == {1: 320, 7: 320, 19: 320}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
