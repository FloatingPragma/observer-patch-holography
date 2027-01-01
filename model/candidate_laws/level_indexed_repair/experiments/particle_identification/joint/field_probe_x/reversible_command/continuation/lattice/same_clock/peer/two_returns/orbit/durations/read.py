"""Compare P and D intervals on the two-return orbit, with and without one grant."""
from bisect import bisect_right
from collections import Counter
from fractions import Fraction
from itertools import pairwise, product
from pathlib import Path
from runpy import run_path

ORBIT = Path(__file__).resolve().parent.parent
BASE = run_path(str(ORBIT / "read.py"))
EXP = next(p for p in ORBIT.parents if p.name == "experiments")
CLOCK = run_path(str(EXP / "collective_current/phase_transport/paired_clock/"
                     "period_bounds/dispatch/rate_error/two_returns.py"))


def bounds(frontiers):
    """Eliminate the relative origin using the latest marked predecessors."""
    low, high = [], []
    for n, j in frontiers[0]:
        for m, k in frontiers[1]:
            # D_j precedes P_n and P_k precedes D_m. Hence (n-k) R > j-m.
            if min(j, k) < 25:
                continue
            if n == k:
                assert j < m
            else:
                (low if n > k else high).append(Fraction(j-m, n-k))
    assert max(low) < 1 < min(high)
    return max(low), min(high)


def decode(i, counts, orders):
    """Read one phase from four F intervals and the order of its replies."""
    assert sorted(counts) == [2, 2, 2, 3]
    a, b = (x for x in orders if x)
    return (3*i - 2*(counts.index(3)+1) - int(a*b > 0)) % 8


def extensions(books, sent, incoming, todo, pair, f, issues, replies, both):
    """Two strict assignments with equal transit on the four measured links."""
    p, d = pair
    for issue, intake in ((8, 8), (12, 4)):
        times = {}
        t = 0
        for j, c in enumerate(books[f], 1):
            t += issue if c < 3 else intake
            times[f, j] = t
        for u in pair:
            for j in issues[u]:
                times[u, j] = times[sent[u, j]] - 1
            dates = [times[u, j] for j in issues[u][24:]]
            assert all(b-a == 144 for a, b in zip(dates, dates[4:]))
        for (u, _), j in replies.items():
            times[u, j] = times[incoming[u, j]] + 1
        CLOCK["extend"](todo, times, sent, incoming, 0, True)
        for (n, a, *_), (m, b, *_) in pairwise(both):
            dp, dd = (times[u, replies[u, m]] - times[u, replies[u, n]] for u in pair)
            assert dp-dd == (b-a)*issue


def review(i, sites, chart, z, q, arm, run):
    p, _, d, _, _, f, y = sites
    pair = p, d
    BASE["VERIFY"]["replay"](chart, sites, run, q, z, "f" if arm else "")
    books = {int(k): bytes.fromhex(w) for k, w in run["words"].items()}
    sent, receipts = CLOCK["match"](chart, books)
    latest, incoming, todo = CLOCK["project"](books, sent, pair)
    sign, pays = BASE["read_f"](books[f], chart[f], p, d, y)
    assert sign == (-1)**z and pays == BASE["payees"](run["words"], chart, sites)
    fixed = BASE["reflection"](pays)
    issues, replies = {}, {}
    for k, u in enumerate(pair):
        issues[u] = [j for j in range(1, len(books[u])+1)
                     if sent.get((u, j), (None,))[0] == f][:104]
        assert len(issues[u]) == 104
        count = 0
        for j, c in enumerate(books[u], 1):
            if c < 3:
                count += 1
                if count > 312:
                    break
            elif incoming[u, j][0] == f:
                assert count % 3 == 0 and (u, count//3) not in replies
                replies[u, count//3] = j
        assert all(((u, n) in replies) == row[k] for n, row in enumerate(pays, 1))

    rank = {j: k for k, j in enumerate(receipts[f], 1)}
    marks, both, orders = [], [], []
    frontiers = [[], []]
    for n in range(25, 105):
        a, b = (sent[u, issues[u][n-1]][1] for u in pair)
        assert b-a == rank[b]-rank[a] == 1-2*i
        assert books[f][min(a, b)-1:max(a, b)] == bytes((4, 5))
        marks.append((rank[a], a))
        for k, u in enumerate(pair):
            v = pair[1-k]
            j = bisect_right(issues[v], latest[u, issues[u][n-1]][1-k])
            assert n-j == 2-int(pays[n-2][k])
            frontiers[k].append((n, j))
        order = 0
        if all(pays[n-1]):
            r, s = (incoming[u, replies[u, n]][1] for u in pair)
            first, last = sorted((r, s))
            assert max(a, b) < first and max(books[f][max(a, b):last]) < 3
            words = tuple(books[u][issues[u][n-1]-1:replies[u, n]] for u in pair)
            order = r-s
            both.append((n, order, words, books[f][first-1:last]))
        orders.append(order)

    intervals = tuple((b-a, t-s) for (a, s), (b, t) in pairwise(marks))
    counts = [c for c, _ in intervals]
    for j in range(76):
        phase = decode(i, counts[j:j+4], orders[j:j+4])
        assert phase == (q + z + arm + 2*j) % 8
    assert len(both) == 40
    matches = []
    for (n, t, w, a), (m, u, v, b) in pairwise(both):
        if fixed:
            assert t == u == 1-2*i and m-n in (1, 3)
        else:
            assert t*u == -2 and m-n == 2
            assert sorted([*pairwise(a), *pairwise(b)]) == [(0, 1), (1, 2), (2, 0)]
            if w == v:
                matches.append((n, m))
    if not fixed and not z and not q:
        assert matches[0] == ((51, 53), (26, 28))[i]
    extensions(books, sent, incoming, todo, pair, f, issues, replies, both)
    return intervals, fixed, len(matches), bounds(frontiers), len(sent)


def check():
    repeated, unchanged = Counter(), Counter()
    ratios = []
    deliveries = 0
    for i, (free, odd) in enumerate(zip(BASE["archive"]("books"), BASE["archive"]("odd"), strict=True)):
        assert free["sites"] == odd["sites"]
        chart = {int(k): v for k, v in free["chart"].items()}
        for k, v in odd["chart"].items():
            assert chart.setdefault(int(k), v) == v
        for z, q in product(range(2), range(8)):
            rows = []
            for arm, lab in enumerate((free, odd)):
                run = lab["runs"][f"{z}{q}" + ("f" if arm else "")]
                intervals, fixed, count, ratio, total = review(i, free["sites"], chart, z, q, arm, run)
                rows.append((intervals, fixed))
                repeated[count] += 1
                ratios.append(ratio)
                deliveries += total
            (a, b), (c, d) = rows
            assert b != d
            counts, steps = (s == t for s, t in zip(zip(*a), zip(*c), strict=True))
            unchanged[i, counts, steps] += 1
    assert repeated == {0: 32, 2: 8, 10: 8, 18: 8, 19: 8}
    assert unchanged == {(i, b, b): 8 for i, b in product(range(2), repeat=2)}
    low, high = zip(*ratios)
    return deliveries, sum(k*n for k, n in repeated.items()), max(low), min(high)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
