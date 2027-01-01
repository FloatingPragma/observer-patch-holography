"""Two equal-cost operations preserve complete single-stream histories."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
from itertools import groupby
from pathlib import Path
from runpy import run_path
import json
import sys

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
OWN = run_path(str(BASE / "own.py"))
D, IDS, C, P = (OWN[k] for k in ("D", "IDS", "C", "P"))
OUT = HERE / "books.json.gz"
M = (23, 47)


def grants(pair, rule, m, first_door):
    _, near, _, other, side, _ = D["outside"](pair)
    if rule == "A":
        return {near: (2 * m - 1 + int(first_door[near] == 2), 4), pair[1]: (m, 1)}
    if rule == "D":
        normal = grants(pair, "A", m, first_door)
        t, amount = normal[near]
        normal[near] = (t - 1 - int(first_door[near] == 1), amount)
        return normal
    if rule == "B":
        return {pair[0]: (m, 4), other: (m - 2, 1)}
    assert rule == "C"
    return {side: (m + int(first_door[side] == 2), 4), other: (m - 2, 1)}


def run(A, a, idx, key, src, mask, q, rev, decision=None):
    _, pair, hand, first = key
    h = a.hand.copy()
    s = a.stock.copy()
    for i, v in enumerate(IDS):
        h[idx[v]] = hand[i]
        s[idx[v]] = int(v not in pair)
    native = A["N"]
    b = native["reserve"](native["Settlement"](replace(a, stock=s, hand=h)), [idx[src]])
    A["FUND"](b, [idx[src]], reverse=rev)
    assert b.settled and not b.credit.any() and not b.debit.any()
    x, y = map(int, (idx[first], idx[59 - first]))
    count = C["T"]["BUDGET"]
    home, near, relay, other, side, far = D["outside"](pair)
    budget = grants(pair, mask, q, {near: 0, side: 0})
    funds = {x: count, y: count, **{int(idx[u]): g for u, (_, g) in budget.items()}}
    visitor = int(idx[relay])
    waiting = decision is not None
    if waiting:
        funds[visitor] = 1
    r = native["reserve"](b, funds)
    offset = (first - int(r.progress[0])) % 2
    A["FUND"](r, {x: count}, limit=1 + offset, reverse=rev)
    assert r.debit[x] == 3 and not r.debit[y] and not r.credit[y]
    pay = {y: count}
    at = 1
    end = 2 * C["T"]["TURNS"]
    doors = {}
    while len(doors) < 2:
        if pay:
            A["FUND"](r, pay, limit=1, reverse=rev)
        else:
            r.advance(limit=1, reverse=rev)
        pay = {}
        at += 1
        assert at < end
        for u in (near, side):
            if r.debit[idx[u]]:
                doors[u] = next(c for c in r.words(idx[u]).tolist() if c < 3)
    settings = grants(pair, mask, q, doors)
    todo = {int(idx[u]): item for u, item in settings.items()}
    assert all(r.credit[i] < t for i, (t, n) in todo.items())
    while todo or waiting:
        assert at < end - 1
        if pay:
            A["FUND"](r, pay, limit=1, reverse=rev)
        else:
            r.advance(limit=1, reverse=rev)
        at += 1
        pay = {}
        for i, (threshold, g) in list(todo.items()):
            if r.credit[i] >= threshold:
                pay[i] = g
                del todo[i]
        if waiting and r.credit[visitor] >= 25:
            w = r.words(visitor).tobytes()
            if w and w[-1] >= 3 and decision(w):
                pay[visitor] = 1
                settings[relay] = (0, 1)
                waiting = False
    A["FUND"](r, pay, limit=end - at, reverse=rev)
    assert not r.remaining and not r.settled and r.debit[x] == r.debit[y] == 480
    log = []
    for u, (_, g) in settings.items():
        loc = [
            cut
            for (worker, cut), gifts in r.funding_log.items()
            if worker == idx[u] and cut and gifts == (g,)
        ]
        assert len(loc) == 1
        log.append([u, loc[0], g])
    raw = [r.words(idx[v]).tobytes().hex() for v in IDS]
    reports = [
        r.front[j, : int(r.credit[idx[v]])].tolist() for j, v in enumerate((40, 19))
    ]
    hashes = []
    for j, v in enumerate((40, 19)):
        pages = list(r.journal(int(idx[v])))
        assert not pages[0]["labels"]
        assert [
            e["grantsSincePrevious"] for e in pages if "grantsSincePrevious" in e
        ] == [[count]]
        cuts = [i + 1 for i, e in enumerate(pages) if e["kind"] == "credit"]
        assert [pages[i - 1]["latestForeignCredit"] for i in cuts] == reports[j]
        # Digests up to the last sponsor receipt before the decision and after.
        m0 = (q - 23) // 3
        hashes.append(
            [P["digest"](pages[: cuts[k - 1]]) for k in range(15 + 2 * m0, 19 + 2 * m0)]
        )
    return [log, raw, reports, hashes]


def acquire(rules="ABC"):
    A = run_path(str(BASE / "acquire.py"))["A"]
    setups = {
        pr: A["R"]["SWAP"](A["R"]["A"]["apparatus"](pr), 40, 19) for pr in (False, True)
    }
    for key in D["singles"]():
        a, idx = setups[key[0]]
        assert idx[40] == 0 and idx[19] == a.bea
        for src in key[1]:
            for mask, q in ((a, t) for a in rules for t in M):
                args = (A, a, idx, key, src, mask, q)
                row = run(*args, False)
                assert row == run(*args, True)
                yield [*key, src, mask, q, *row]


def native(record):
    rows = list(acquire())
    data = json.dumps(rows, separators=(",", ":")).encode()
    print(len(rows), sha256(data).hexdigest(), flush=True)
    if record:
        with OUT.open("xb") as f:
            f.write(compress(data, mtime=0))
    assert decompress(OUT.read_bytes()) == data


SHA = "530344873aebe36ea1beada10bbd8f7b75b3197a9b3944517157cb404480ae7c"


def collect(path=OUT, digest=SHA):
    data = decompress(path.read_bytes())
    assert sha256(data).hexdigest() == digest
    panels = {(key, m): {} for key in D["singles"]() for m in M}
    slots = {pr: D["P"]["slots"](pr) for pr in (False, True)}
    for pr, pair, h, first, src, rule, m, log, raw, front, hashes in json.loads(data):
        pair = tuple(pair)
        key = pr, pair, tuple(h), first
        home, near, relay, other, side, far = D["outside"](pair)
        b = tuple(map(bytes.fromhex, raw))
        assert C["reports"](pr, b) == front
        assert all(b[i].count(2) == 160 for i in (0, 7))
        books = P["addresses"]((b, front, hashes), home)
        doors = {u: next(c for c in b[IDS.index(u)] if c < 3) for u in (near, side)}
        settings = grants(pair, rule, m, doors)
        assert [(u, g) for u, cut, g in log] == [
            (u, g) for u, (t, g) in settings.items()
        ]
        for u, cut, g in log:
            w = b[IDS.index(u)]
            t = [i + 1 for i, r in enumerate(w) if r >= 3][settings[u][0] - 1]
            while t < len(w) and w[t] >= 3:
                t += 1
            assert t == cut
            if u in doors:
                assert w.index(doors[u]) < cut
        # Keep the last intake even if the relay has not issued again.
        w = b[IDS.index(relay)]
        g = [tuple(z) for _, z in groupby(w, lambda x: x >= 3)]
        groups = list(zip(g[::2], g[1::2] + [()]))
        blocks = []
        for incoming, exits in groups:
            sources = [slots[pr][relay][c - 3] for c in incoming]
            assert sources.count(far) == 1 and len(sources) == len(set(sources))
            blocks.append((int(pair[1] in sources), int(other in sources), exits))
        assert len(blocks) == 160
        index = pair.index(src), rule
        assert index not in panels[key, m]
        panels[key, m][index] = (books, blocks, w)
    return panels


def diff(rows):
    assert len({len(r) for r in rows}) == 1
    return next((i + 1 for i, v in enumerate(zip(*rows)) if len(set(v)) > 1), None)


def inspect(panel, m):
    assert set(panel) == {(i, rule) for i in range(2) for rule in "ABC"}
    # The four active trials, then the two controls.
    rows = [panel[i, rule] for rule in "ABC" for i in range(2)]
    x, y = ([tuple(b[d] for b in z) for _, z, _ in rows] for d in (0, 1))
    j = (m - 23) // 3
    n = next(t for t in range(25, 29) if x[0][t - 1] and y[0][t - 1]) + 7 + 4 * j
    assert diff([z for _, z, _ in rows]) == n
    assert diff(x) == diff(y) == n
    assert [(a[n - 1], b[n - 1]) for a, b in zip(x, y)] == [
        (1, 0),
        (0, 0),
        (0, 1),
        (1, 1),
        (0, 1),
        (0, 1),
    ]
    # The first two intakes suffice even without payer labels.
    for i, (_, blocks, _) in enumerate(rows):
        pair = blocks[n - 1 : n + 1]
        assert sum(x for x, y, e in pair) == sum(y for x, y, e in pair) == 1
        sizes = tuple(len(e) for x, y, e in pair)
        assert sizes == ((2, 2), (1, 3), (2, 2), (3, 1), (2, 2), (2, 2))[i]
        # The two-point alternating component changes sign with a common change of origin.
        dx, dy = (pair[0][d] - pair[1][d] for d in (0, 1))
        assert dx * dx == dy * dy == 1
        assert sizes[0] - sizes[1] == dx + dy
        assert (sizes[0] - sizes[1]) ** 2 == 2 + 2 * dx * dy
        assert (dx * dy == 1) == (i in (1, 3))
    # Five intakes starting with the first difference, including the control.
    windows = [
        ("".join(map(str, a[n - 1 : n + 4])), "".join(map(str, b[n - 1 : n + 4])))
        for a, b in zip(x, y)
    ]
    assert windows == [
        ("10100", "01010"),
        ("01100", "01010"),
        ("01100", "10010"),
        ("10100", "10010"),
        ("01001", "10101"),
        ("01001", "10101"),
    ]

    def adjacency(w):
        return sum(u == v == "1" for u, v in zip(w, w[1:] + w[:1]))

    for i, (a, b) in enumerate(windows[:4]):
        assert a.count("1") == b.count("1") == 2
        assert sum(u == v == "1" for u, v in zip(a, b)) == i % 2
        assert adjacency(a) == (i % 2) ^ (i // 2)
        assert adjacency(b) == 0
    for side in (x, y):
        assert all(sum(side[i]) == sum(side[i + 1]) for i in (0, 2, 4))
    assert x[0] == x[3] and x[1] == x[2]
    assert y[0] == y[1] and y[2] == y[3]
    assert rows[4][2] == rows[5][2]
    for d in (0, 1):
        books = [b[d][0] for b, _, _ in rows]
        hashes = [b[d][1] for b, _, _ in rows]
        for pos in range(4):
            stop = 15 + 2 * j + pos
            for i in range(6):
                for lft in range(i):
                    assert (hashes[i][pos] == hashes[lft][pos]) == (
                        books[i][:stop] == books[lft][:stop]
                    )
        # No sponsor sees any difference through its own turn n-1.
        assert len({tuple(row for row in b if row[0] < n) for b in books}) == 1
        if d == 1:
            assert books[4] == books[5]
        else:
            assert books[4] != books[5]
    return n


def check():
    panels = collect()
    stops = [inspect(panel, m) for (key, m), panel in panels.items()]
    assert len(panels) == 40 and set(stops) == {32, 33, 34, 64, 65, 66}
    print(
        "40 comparisons. All 160 intakes matched on each individual stream. Both streams together distinguish every active pair. Control passed."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    if "--record" in sys.argv or "--native" in sys.argv:
        native("--record" in sys.argv)
    check()
