"""One extra grant reads out a relative arrival time at fixed opening."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
from itertools import groupby
from pathlib import Path
from runpy import run_path
import json
import sys

HERE = Path(__file__).resolve().parent
BASE = HERE
OWN = run_path(str(BASE / "own.py"))
D, IDS, C, P = (OWN[k] for k in ("D", "IDS", "C", "P"))
OUT = HERE / "readout.json.gz"
Q = (8, 12, 16, 24, 32)
MENU = ((0, 0), (1, 0), (2, 0), (3, 0), (0, 16), *((3, q) for q in Q))


def grants(pair, mask, q):
    _, near, relay, *_ = D["outside"](pair)
    g = {}
    if mask & 1:
        g[near] = 21
    if mask & 2:
        g[pair[1]] = 10
    if q:
        g[relay] = 6 * q - 3
    return g


def run(A, a, idx, key, src, mask, q, rev, *, residents=None, threshold=None):
    _, pair, hand, first = key
    h = a.hand.copy()
    s = a.stock.copy()
    for i, v in enumerate(IDS):
        h[idx[v]] = hand[i]
        s[idx[v]] = int(v not in pair if residents is None else v in residents)
    native = A["N"]
    dep = [idx[src]] if src is not None else []
    b = native["reserve"](native["Settlement"](replace(a, stock=s, hand=h)), dep)
    if dep:
        A["FUND"](b, dep, reverse=rev)
    else:
        b.advance(reverse=rev)
    assert b.settled and not b.credit.any() and not b.debit.any()
    x, y = map(int, (idx[first], idx[59 - first]))
    count = C["T"]["BUDGET"]
    schedule = grants(pair, mask, q)
    if threshold is not None:
        assert mask == 0 and q and len(schedule) == 1
        schedule[next(iter(schedule))] = threshold
    todo = {int(idx[u]): n for u, n in schedule.items()}
    r = native["reserve"](b, {x: count, y: count, **dict.fromkeys(todo, 1)})
    offset = (first - int(r.progress[0])) % 2
    A["FUND"](r, {x: count}, limit=1 + offset, reverse=rev)
    assert r.debit[x] == 3 and not r.debit[y] and not r.credit[y]
    pay = {y: count}
    at = 1
    end = 2 * C["T"]["TURNS"]
    while todo:
        assert at < end - 1
        if pay:
            A["FUND"](r, pay, limit=1, reverse=rev)
        else:
            r.advance(limit=1, reverse=rev)
        at += 1
        pay = {}
        for i, target in list(todo.items()):
            if r.credit[i] >= target:
                pay[i] = 1
                del todo[i]
    A["FUND"](r, pay, limit=end - at, reverse=rev)
    assert not r.remaining and not r.settled and r.debit[x] == r.debit[y] == 480
    log = []
    for u in schedule:
        loc = [
            cut
            for (worker, cut), gifts in r.funding_log.items()
            if worker == idx[u] and cut and gifts == (1,)
        ]
        assert len(loc) == 1
        log.append([u, loc[0]])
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
        k = (threshold + 3) // 3 if threshold else 2 * (q or 16)
        hashes.append(
            [
                P["digest"](pages),
                P["digest"](pages[: cuts[k - 1]]),
                P["digest"](pages[: cuts[k]]),
            ]
        )
    return [log, raw, reports, hashes]


def acquire():
    A = run_path(str(BASE / "acquire.py"))["A"]
    setups = {
        pr: A["R"]["SWAP"](A["R"]["A"]["apparatus"](pr), 40, 19) for pr in (False, True)
    }
    for key in OWN["cases"]():
        a, idx = setups[key[0]]
        assert idx[40] == 0 and idx[19] == a.bea
        for src in key[1]:
            for mask, q in MENU:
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


SHA = "8be09f3ab1303509e23721ccafcae4d329e10bce0c582d7b3665d82d8f5ec87c"


def collect():
    data = decompress(OUT.read_bytes())
    assert sha256(data).hexdigest() == SHA
    panels = {key: {} for key in OWN["cases"]()}
    slots = {pr: D["P"]["slots"](pr) for pr in (False, True)}
    for pr, pair, h, first, src, mask, q, log, raw, front, hashes in json.loads(data):
        pair = tuple(pair)
        key = pr, pair, tuple(h), first
        home, _, relay, other, _, far = D["outside"](pair)
        b = tuple(map(bytes.fromhex, raw))
        assert C["reports"](pr, b) == front
        assert all(b[i].count(2) == 160 for i in (0, 7))
        books = P["addresses"]((b, front, hashes), home)
        expected = grants(pair, mask, q)
        assert [u for u, cut in log] == list(expected)
        for u, cut in log:
            w = b[IDS.index(u)]
            t = [i + 1 for i, r in enumerate(w) if r >= 3][expected[u] - 1]
            while t < len(w) and w[t] >= 3:
                t += 1
            assert t == cut
        # A group of receipts followed by the issues it supports.
        w = b[IDS.index(relay)]
        g = [tuple(z) for _, z in groupby(w, lambda x: x >= 3)]
        groups = list(zip(g[::2], g[1::2]))
        doors = slots[pr][relay]
        assert D["P"]["NEAR"][IDS.index(relay)][0] == far
        blocks = []
        for a, exits in groups:
            sources = [doors[c - 3] for c in a]
            assert sources.count(far) == 1 and len(sources) == len(set(sources))
            blocks.append((int(pair[1] in sources), int(other in sources), exits))
        # Match every return with the turn on which its sponsor sees it.
        assert [n for n, (_, _, exits) in enumerate(blocks, 1) if 0 in exits] == [
            n for n, k in books[1][0]
        ]
        if mask == 3 and q:
            j = 4 * q - 2
            assert dict(log)[relay] == 12 * q - 7 == sum(map(len, g[: 2 * j + 1]))
            assert (
                sum(x for x, y, e in blocks[: j + 1])
                == sum(y for x, y, e in blocks[: j + 1])
                == q - 1
            )
        index = (mask, q, pair.index(src))
        assert index not in panels[key]
        panels[key][index] = (books, blocks)
    return panels


def first_difference(a, b):
    for j, (x, y) in enumerate(zip(a, b), 1):
        if x != y:
            return j
    assert a == b
    return 0


def inspect(panel):
    assert set(panel) == {(mask, q, i) for mask, q in MENU for i in (0, 1)}
    results = {}
    for mask, q in MENU:
        k = 2 * (q or 16)
        (b, _), (c, _) = (panel[mask, q, i] for i in (0, 1))
        for (left, lh), (r, rh) in zip(b, c):
            assert (left == r) == (lh[0] == rh[0])
            for j in (0, 1):
                assert (left[: k + j] == r[: k + j]) == (lh[j + 1] == rh[j + 1])
        results[mask, q] = tuple(
            first_difference(left[0], r[0]) for left, r in zip(b, c)
        )
    assert results == {
        (0, 0): (0, 0),
        (1, 0): (10, 11),
        (2, 0): (11, 9),
        (3, 0): (0, 0),
        (0, 16): (34, 34),
        **{(3, q): (2 * q + 3, 2 * q + 1) for q in Q},
    }
    for i in (0, 1):
        quiet, base = panel[3, 0, i]
        pattern = [(0, 0), (1 - i, 1), (0, 0), (i, 0)]
        assert [(x, y) for x, y, e in base[20:156]] == pattern * 34
        for q in Q:
            books, blocks = panel[3, q, i]
            j = 4 * q - 2
            assert blocks[:j] == base[:j] and base[j] == (0, 0, (2,))
            assert blocks[j : j + 4] == [
                (0, 0, (2, 0)),
                (i, 0, (1, 2) if i else (1,)),
                (0, 0, (0,) if i else (2,)),
                (1 - i, 1, (1, 2) if i else (0, 1, 2)),
            ]
            assert first_difference(quiet[1][0], books[1][0]) == 2 * q
            assert quiet[1][0][2 * q - 1] == (4 * q, 2 * q - 2)
            assert books[1][0][2 * q - 1 : 2 * q + 1] == (
                (4 * q - 1, 2 * q - 2),
                (4 * q + 2 - i, 2 * q - 2 * i),
            )
            assert books[0][0][2 * q + 2][1] == 2 * q + i
    return len(Q)


def check():
    panels = collect()
    assert len(panels) == 8
    n = sum(inspect(panel) for panel in panels.values())
    print(
        f"{n} fixed-opening readouts across {len(panels)} settings, including both source arms. Quiet and partial controls passed."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    if "--record" in sys.argv or "--native" in sys.argv:
        native("--record" in sys.argv)
    check()
