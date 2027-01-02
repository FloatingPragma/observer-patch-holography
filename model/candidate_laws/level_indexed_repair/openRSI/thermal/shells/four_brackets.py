"""Check the 1364/1251 delay region and return at credit 21. See FOUR_BRACKETS.md."""

from collections import defaultdict
from fractions import Fraction as Q
from graphlib import TopologicalSorter
from gzip import decompress
from hashlib import sha256
from itertools import groupby, product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LOAD = run_path(str(HERE / "load.py"))
A, B = 1364, 1251
HALF = Q(1, 2)


def updates(words):
    # Only A and B. After A's initial fill each nonempty intake of at
    # most three units funds an equal payout. Number completed intakes
    # by cumulative credit and identify payments by their posting number.
    intakes, batch = {}, {}
    for u in (A, B):
        p = credit = 0
        sizes = []
        for issue, entries in groupby(words[u], key=lambda w: w % 8 < 3):
            n = len(list(entries))
            assert 1 <= n <= 3
            if issue:
                assert sizes.pop() == n
            else:
                sizes.append(n - (u == A and p == 0))
                credit += n
                intakes[u, credit] = (u, p + n)
            for i in range(p + 1, p + n + 1):
                batch[u, i] = (u, p + n), credit, p + 1
            p += n
        assert not sizes
    return intakes, batch


def records(words, links, rev):
    intakes, batch = updates(words)
    sent, got = defaultdict(list), defaultdict(list)
    parents = {}
    for u, book in words.items():
        order = sorted((v for v in links[u] if v in links), reverse=rev)
        for i, w in enumerate(book, 1):
            parents[u, i] = [(u, i - 1)] if i > 1 else []
            k = w % 8
            if k < 3:
                sent[u, links[u][k]].append(i)
            else:
                got[order[k - 3], u].append(i)
    assert sent.keys() == got.keys()
    for (u, v), issues in sent.items():
        for i, j in zip(issues, got[u, v], strict=True):
            assert words[u][i - 1] >> 3 == words[v][j - 1] >> 3
            parents[v, j].append((u, i))
            # Also allow the stronger demand of complete batches at A and B.
            end = batch[u, i][0] if u in (A, B) else (u, i)
            first = batch[v, j][2] if v in (A, B) else j
            if end != (u, i) or first != j:
                parents[v, first].append(end)

    # The indirect path uses only signed order and actual transfers.
    u, p = intakes[A, 8]
    for v in (1485, 1586, 1463, 1344, B):
        k = next(k for k, i in enumerate(sent[u, v]) if i > p)
        u, p = v, got[u, v][k]
    assert (u, p) == intakes[B, 4]

    def rows(u, v):
        for i, j in zip(sent[u, v], got[u, v], strict=True):
            dispatch, before, _ = batch[u, i]
            _, arrival, _ = batch[v, j]
            after = next(c for h, c in intakes if h == u and c > before)
            yield dispatch, before, after, arrival

    fwd, revs = rows(A, B), rows(B, A)
    return (
        parents,
        intakes,
        [next(fwd) for _ in range(7)],
        [next(revs) for _ in range(6)],
    )


def projected_order(parents, selected):
    # Keep all precedence constraints between selected events, including
    # those carried through arbitrarily many undated postings.
    previous, tests = {}, set()
    for p in TopologicalSorter(parents).static_order():
        past = set().union(*(previous[q] for q in parents[p]))
        if p in selected:
            tests.update((q, p) for q in past)
            past = {p}
        previous[p] = past
    return tests


def parameters(a, b, c, d):
    r = Q(7, 8) + a / Q(72)
    s = 12 - 9 * r + b * (8 * r - 7)
    z = 8 - 4 * r + c * (8 - 9 * r)
    theta = 8 - 4 * r + d * (z - 8 + 4 * r)
    return r, s, z, theta


def predictions(f1, f4, g1, g4, return_bracket, outward_bracket):
    # Read only the four anchors and the sender's two brackets.
    _, hi, first = f1
    lo, _, later = f4
    _, stop, early = g1
    start, _, late = g4
    rates = (Q(lo - hi, later - first), Q(late - early, start - stop))
    assert rates == (Q(7, 8), Q(8, 9))
    a, b = return_bracket
    back = (
        min(early + r * (a - stop) for r in rates),
        max(late + r * (b - start) for r in rates),
    )
    a, b = outward_bracket
    out = (
        min(first + (a - hi) / r for r in rates),
        max(later + (b - lo) / r for r in rates),
    )
    assert back == (Q(81, 4), Q(64, 3)) and out == (19, Q(143, 7))
    assert 20 <= back[0] < 21 < back[1] <= 22
    assert 19 <= out[0] < 20 < out[1] <= 21
    return 21, 20


def verify(parents, intakes, fwd, revs):
    back, out = predictions(
        fwd[0][1:], fwd[3][1:], revs[0][1:], revs[3][1:], revs[5][1:3], fwd[6][1:3]
    )
    assert revs[5][3] == back and fwd[6][3] == out - 1
    assert [p[1:] for p in fwd] == [
        (4, 5, 1),
        (6, 8, 3),
        (9, 10, 6),
        (12, 13, 9),
        (15, 16, 13),
        (18, 19, 16),
        (21, 22, 19),
    ]
    assert [p[1:] for p in revs] == [
        (3, 4, 8),
        (6, 7, 10),
        (9, 10, 13),
        (13, 14, 16),
        (15, 16, 18),
        (18, 19, 21),
    ]
    dated = {
        ev: (u, k)
        for (u, k), ev in intakes.items()
        if u == A and 4 <= k <= 21 or u == B and 1 <= k <= 19
    }
    tests = projected_order(parents, set(dated) | {w[0] for w in fwd[:6] + revs})
    assert (intakes[A, 8], intakes[B, 4]) in tests
    limits, differences = [], []
    for t in [*product((0, 1), repeat=4), (HALF,) * 4]:
        r, s, z, theta = parameters(*t)
        dates = {ev: k if u == A else theta + r * k for ev, (u, k) in dated.items()}
        for ev, _, _, j in fwd[:6]:
            dates[ev] = s + r * j
        for ev, _, _, j in revs:
            dates[ev] = j + theta - z
        assert all(dates[p] <= dates[q] for p, q in tests)
        if t[0] == HALF:
            assert all(dates[p] < dates[q] for p, q in tests)
        limits.append(z - s)
        differences.append(2 * theta - s - z)
        assert theta - s >= 3 * (z - theta)
    assert (min(limits), max(limits), min(differences)) == (Q(1, 3), HALF, Q(1, 4))


def check():
    raw = decompress((HERE / "load.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == LOAD["DIGEST"]
    _, links, _, inner, loads, menu = LOAD["PLAN"]["setup"]()
    assert A in loads[9] and B not in loads[9] and inner.isdisjoint((A, B))
    for priority, (rev, trials) in zip((False, True), json.loads(raw), strict=True):
        assert rev == priority
        for j, name in ((3, "low"), (2, "inside")):
            radius, key, rows, _ = trials[j]
            assert (radius, key) == (9, name)
            assert not ({A, B} & set(menu[key]))
            words = {u: bytes.fromhex(h)[:n] for u, n, h in rows if n}
            parents, intakes, fwd, revs = records(words, links, rev)
            verify(parents, intakes, fwd, revs)
            print(
                key,
                rev,
                len(parents),
                "postings, reverse 6 at",
                revs[5][3],
                "forward 7 at",
                fwd[6][3],
            )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
