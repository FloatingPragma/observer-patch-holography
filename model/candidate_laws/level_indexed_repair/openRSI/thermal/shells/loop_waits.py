"""Local wait alternatives and nested exposure tests. See LOOP_WAITS.md."""

from collections import Counter
from fractions import Fraction
from gzip import decompress
from hashlib import sha256
from itertools import pairwise
import json
from pathlib import Path
from runpy import run_path

X = run_path(str(Path(__file__).resolve().with_name("crossing_return.py")))
R, L = X["R"], X["L"]
# Rows indexed by transfer count to stop. Columns A1,A2,B1,B2,C1,C2.
COUNTS = {
    91: (10, 62, 72, 6, 80, 4),
    89: (8, 62, 70, 6, 78, 4),
    81: (4, 58, 62, 6, 70, 4),
}
WAIT = {(3434, 3253, 3074): 2, (3434, 3253, 3434): 6, (2901, 2732, 2569): 4}
PHASE = {(3434, 3253, 23): 2, (3434, 3253, 24): 6, (2901, 2732, 53): 4}


def compare(p, prep, pulse, books):
    """Freeze both signed prefixes immediately before each matched payment."""
    hist = {u: b"".join(step.get(u, b"") for step in prep) for u in set(p)}
    gaps = []
    for u, first in [(3251, 18), (3070, 17), (2897, 15)]:
        assert sum(k % 8 >= 3 for k in hist[u]) == first - 1
        book = hist[u] + pulse[u]
        assert books.setdefault(u, book) == book
        i, j, k = [i for i, v in enumerate(p) if v == u]
        gaps.extend((slice(i, j), slice(j, k)))
    signs = {u: iter(q) for u, q in pulse.items()}
    keys = []
    for u, v in pairwise(p):
        keys.append((u, v, hist[u], hist[v]))
        hist[u] += bytes([next(signs[u])])
        hist[v] += bytes([next(signs[v])])
    # Only post-arrival issues occur in the six windows.
    return tuple(
        tuple((p[i - 1], *keys[i]) for i in range(s.start, s.stop)) for s in gaps
    )


def verify(rows, slots, links):
    for n in COUNTS:
        windows = rows[n]
        assert tuple(map(len, windows)) == COUNTS[n]
        full = tuple(Counter(q[1:] for q in win) for win in windows)
        a, b, c, d, e, f = full
        assert c + d > a + b and e > c + d
        margins = (c + d - a - b, e - c - d, d, f)
        if n == 91:
            reference = margins
        else:
            assert margins == reference
        for index, win in enumerate(windows):
            assert all(3 <= pre[-1] < 6 for _, _, _, pre, _ in win)
            assert all(max(pre) < 6 for _, _, _, pre, _ in win)
            turns = sum(1 + WAIT.get((r, u, v), 0) for r, u, v, _, _ in win)
            phases = sum(
                1 + PHASE.get((r, u, sum(w % 8 >= 3 for w in pre)), 0)
                for r, u, _, pre, _ in win
            )
            assert turns == phases == COUNTS[91][index]

    # At the common issue to 3074, the two receipts exchanged places.
    for n, incoming in [(91, [3434, 3436]), (89, [3436, 3434])]:
        [sender] = [s for _, u, v, s, _ in rows[n][0] if (u, v) == (3253, 3074)]
        assert [slots[3253][w - 3] for w in sender[-3:] if w >= 3] == incoming
        assert sender[-2] == links[3253].index(3436)

    # Full prefixes, turns, sender totals and per-payer ordinals.
    features = [
        lambda r, u, v, s, t: (u, v, s, t),
        lambda r, u, v, s, t: (r, u, v),
        lambda r, u, v, s, t: (u, v, bytes(sorted(s))),
        lambda r, u, v, s, t: (r, u, s.count(s[-1])),
    ]
    for j, key in enumerate(features):
        long, medium = [
            [Counter(key(*q) for q in win) for win in rows[n]] for n in (91, 89)
        ]
        assert long[1::2] == medium[1::2]
        extra, missing = long[0] - medium[0], medium[0] - long[0]
        for i in (2, 4):
            assert long[i] - medium[i] == extra and medium[i] - long[i] == missing
        assert (extra.total(), missing.total()) == [(6, 4), (3, 1), (2, 0), (2, 0)][j]
        if j == 1:
            assert extra == Counter(
                [(3434, 3253, 3436), (3253, 3436, 3253), (3436, 3253, 3074)]
            )
            assert missing == Counter([(3434, 3253, 3074)])
        if missing:
            # Give the medium-only terms the upper price and all others one.
            ratio = Fraction(extra.total(), missing.total())

            def charge(bag, ratio=ratio, missing=missing):
                return sum(q * (ratio if k in missing else 1) for k, q in bag.items())

            assert charge(long[0]) == charge(medium[0])

    x, y, z = zip(
        *[
            (Fraction(a, b), Fraction(c, d), Fraction(e, f))
            for a, b, c, d, e, f in COUNTS.values()
        ],
        strict=True,
    )
    assert (1 + x[0]) / (1 + x[1]) > (1 + y[0]) / (1 + y[1]) > z[0] / z[1] > 1
    assert (
        z[1] + (y[2] - y[1]) * (z[0] - z[1]) / (y[0] - y[1]) == z[2] == Fraction(35, 2)
    )


def check():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    raw = decompress(R["CROSS_FILE"].read_bytes())
    assert sha256(raw).hexdigest() == X["DIGEST"]
    _, links, hand, _, loads, _, stored = R["A"]["load"]()
    assert [rev for rev, _ in stored] == [False, True]
    for (rev, trials), (flag, (pre, donors, _)) in zip(
        stored, json.loads(raw), strict=True
    ):
        assert rev == flag and len(donors) == 209
        slots = {
            u: sorted((v for v in row if v in links), reverse=rev)
            for u, row in links.items()
        }
        start = L["CHECK"]["A"]["start"](links, hand, loads, trials, "low", False)
        advance, examine, _ = X["readers"](links, slots, loads, start, rev)
        base = advance(start, R["common"](), pre)
        common = [R["A"]["words"](trials, "low", False), *map(L["unpack"], pre)]
        rows, books, cases = {}, {}, {}
        for donor, step, trial in donors:
            state = advance(base, [[donor]], [step])
            _, _, p = examine(state, [*pre, step], trial)
            n = len(p) - 1
            cases[donor] = n
            if 3251 in p:
                row = compare(
                    p, [*common, L["unpack"](step)], L["unpack"](trial[1]), books
                )
                assert row == rows.setdefault(n, row)
        assert Counter(cases.values()) == {91: 42, 89: 3, 81: 90, 3: 74}
        assert [cases[u] for u in (4230, 3633, 1350)] == [91, 89, 81]
        verify(rows, slots, links)
        print(
            rev,
            "135 deliveries, 3 common books, nested gaps and both wait controls verified",
        )
    return True


if __name__ == "__main__":
    check()
