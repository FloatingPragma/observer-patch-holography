"""Predict a comparison of signed orders and explain when a receipt count misses it."""

from gzip import decompress
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path
import json
import sys

HERE = Path(__file__).resolve().parent
G = run_path(str(HERE / "six.py"))
S, Q, P = G["S"], G["Q"], G["P"]
OUT = HERE / "last_issue.json.gz"
DIGEST = "95fd88c8446e1a8b40e22c4f1898f4782b3cb544d804288fa5984ef204878f33"


def cases():
    return product(
        (False, True),
        (3, 9, 15, 21),
        (0, 1),
        (0, 1),
        (114, 115, 113, 116, 112, 111, 110, 109, 108),
    )


def acquire():
    yield from G["acquire"](cases())


def records():
    data = decompress(OUT.read_bytes())
    assert sha256(data).hexdigest() == DIGEST
    rows = json.loads(data)
    assert [tuple(r[:5]) for r in rows] == list(cases())
    if "--native" in sys.argv:
        assert list(acquire()) == rows
    return rows


def last(books, links, k):
    """Trace receipt k at 19 backwards, stopping at issues from 40."""
    assert P["U"][0] == 19 and P["U"][-1] == 40
    end = [-1] * 8
    end[0] = S["receipt"](books[0], k) - 1
    while True:
        old = end[:]
        for i in range(7):
            for here, sender, there in links[i]:
                if here > end[i]:
                    break
                end[sender] = max(end[sender], there)
        if old == end:
            break
    assert end[7] >= 0 and books[7][end[7]] == 2
    prefix = books[7][: end[7] + 1]
    return prefix.count(2), sum(c >= 3 for c in prefix)


def read(row):
    pr, s, a, c, n, log, raw, (marks, _), bills, _ = row
    b = tuple(map(bytes.fromhex, raw))
    links = P["G"]["ROUTES"](pr, b)
    t = S["turns"](b[0])
    j = Q["short"](t) + 1
    assert j == 21 + 2 * s
    cut = S["receipt"](b[5], 54 + 3 * s)
    assert S["sample"](b[5], 10, 54 + 3 * s, check_rates=True) == 1 + 2 * (a ^ c)
    price = G["orders"](s, c, n)
    for u, pos, g in log:
        goal, cost = price[u].pop(0)
        w = b[P["U"].index(u)]
        start = S["receipt"](w, goal)
        assert (
            g == cost
            and start <= pos
            and all(k >= 3 for k in w[start:pos])
            and w[pos] < 3
        )
    assert not any(price.values())
    # No timestamps or marks enter the search. Compare the native reports afterwards.
    pair = [last(b, links, k) for k in (j + 20, j + 21)]
    issues, seen = zip(*pair, strict=True)
    assert list(seen) == marks[j + 19 : j + 21]
    ticks = S["turns"](b[7])
    assert seen[1] - seen[0] == sum(issues[0] <= t < issues[1] for t in ticks)
    for k, (pos, word, rc) in enumerate(bills, j + 20):
        assert rc == 8 and pos == S["receipt"](b[0], k)
        assert len(bytes.fromhex(word)) == 600 + k - 3 * t[k - 1]
    return tuple(t - 4 * s for t in issues), ticks[j + 19] - 4 * s, b[5][:cut]


def check(fresh):
    first = run_path(str(HERE / "phase_clock.py"))["first_influence"]
    old = G["records"]()
    rows = [r for r in old if r[4]] + fresh
    panel = {tuple(r[:5]): r for r in rows}
    assert len(panel) == len(rows) == 368
    prefixes, after, misses, transition = {}, {}, {}, {}
    for row in rows:
        p, s, a, c, n, log, raw, (marks, _), bills, _ = row
        pair, when, prefix = read(row)
        assert prefixes.setdefault((p, s, a, c), prefix) == prefix
        j = 21 + 2 * s
        b = tuple(map(bytes.fromhex, raw))
        downstream = first(b, P["G"]["ROUTES"](p, b), len(prefix) - 1, 5)
        assert downstream[0] == j + 16
        pos = max(k for u, k, _ in log if u == 8)
        available = downstream[1] <= sum(code >= 3 for code in b[1][:pos])
        after[n] = after.get(n, 0) + int(available)
        predicted = 78 + (1 - a) * c, 79 - a * (1 - c)
        if pair != predicted:
            assert n == 116 and a == c == 1 and pair == (79, 79)
        miss = pair[1] - pair[0] != 1 - (a ^ c)
        assert miss == (n == 116 and a == c == 1)
        misses[n] = misses.get(n, 0) + int(miss)
        rise = marks[j + 20] - marks[j + 19]
        assert (rise != pair[1] - pair[0]) == (n >= 115 and a == c == 0)
        if n in (114, 115) and not a and not c:
            assert when == (78 if n == 114 else 79)
        if n == 114:
            later = panel[p, s, a, c, 115]
            assert raw[0] == later[6][0] and bills == later[8]
            alt = later[7][0]
            differences = [
                k for k, (x, y) in enumerate(zip(marks, alt, strict=True), 1) if x != y
            ]
            assert differences == ([j + 21] if a == c == 0 else [])
            transition[p, s, a, c] = differences
    assert len(transition) == 72
    assert after == {
        n: (0 if n == 108 else 16 if n == 109 else 72 if n in (114, 115) else 32)
        for n in range(108, 117)
    }
    assert misses == {n: (8 if n == 116 else 0) for n in range(108, 117)}
    print(
        "64 fresh central settings, all 256 fresh predictions at 108 through 115 passed."
    )
    print(
        "At 116, eight misses. Earliest tested threshold with every probe after the sample is 110."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check(records())
