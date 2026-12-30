"""Cross-check receipt rates on distinct payers, including the complete working windows."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from graphlib import TopologicalSorter
from os.path import commonprefix
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE / "read.py"))
ORD = OLD["LAB"]
F, R, B, P = (ORD[k] for k in ("F", "R", "B", "P"))
W = 63119
KEYS = (*ORD["CLOCKS"], W)
load = OLD["load"]


def unpack(row):
    return {int(u): (near, order, bytes.fromhex(raw))
            for u, (near, order, raw) in row["books"].items()}


def events(panel):
    """Match issues and receipts directly by lane ordinal, independently of projection."""
    past, future, sent = {}, defaultdict(list), defaultdict(list)
    received = Counter()
    ticks = defaultdict(list)
    for u, (near, order, book) in panel.items():
        for i, t in enumerate(book, 1):
            past[u, i] = [(u, i-1)] if i > 1 else []
            if t < 3 and near[t] in panel:
                sent[u, near[t]].append((u, i))
            elif t >= 3 and order[t-3] in panel:
                ticks[u, order[t-3]].append((u, i))
    for (u, v), marks in ticks.items():
        for issue, mark in zip(sent[v, u], marks, strict=True):
            past[mark].append(issue)
            received[v, u] += 1
    assert all(received[k] == len(a) for k, a in sent.items())
    for e, preds in past.items():
        for parent in preds:
            future[parent].append(e)
    return ticks, past, future, list(TopologicalSorter(past).static_order())


def brackets(graph, phases):
    """Nearest marks on each side in the causal order. None means unbounded."""
    ticks, past, future, order = graph
    pinned = {e: 4*n + offset for k, offset in phases.items()
              for n, e in enumerate(ticks[k], 1)}
    lo, hi = {}, {}
    for edges, seq, out, best in ((past, order, lo, max), (future, reversed(order), hi, min)):
        for e in seq:
            t = best((out[v] for v in edges[e] if out[v] is not None), default=None)
            if e in pinned:
                assert t is None or (t < pinned[e] if out is lo else t > pinned[e])
                t = pinned[e]
            out[e] = t
    return lo, hi


def training(panel):
    graph = events(panel)
    lo, hi = brackets(graph, {(R, F): 1, (B, F): 3})
    return {link: [(lo[e], hi[e]) for e in events_on_link]
            for link, events_on_link in graph[0].items() if set(link).isdisjoint((F, R, B))}


def select(old):
    trials = [training(unpack(row)) for key, row in old.items()
              if key.startswith("52/") and key.endswith("/three")]
    assert len(trials) == 4 and all(t.keys() == trials[0].keys() for t in trials)
    allowed = {}
    for link in trials[0]:
        rows = [t[link] for t in trials]
        if not all(any(a is not None and b is not None for a, b in seq) for seq in rows):
            continue
        low = max(a-4*i for seq in rows for i, (a, _) in enumerate(seq, 1) if a is not None)
        high = min(b-4*i for seq in rows for i, (_, b) in enumerate(seq, 1) if b is not None)
        if low < high:
            allowed[link] = low, high
    assert allowed == {(W, P): (-1, 1)}


def flight(panel):
    graph = events(panel)
    for pair, expected in (((W, P), (7, 9, 8, 11)), ((R, F), (7, 8, 9, 10)),
                           ((B, F), (7, 8, 9, 9))):
        lo, hi = brackets(graph, {pair: 0})
        assert (lo[F, 47], hi[F, 47], lo[B, 54], hi[B, 54]) == tuple(4*t for t in expected)


def constraints(d, anchors):
    # Reuse interval() with the anchored dates scaled to quarter periods.
    # (F, x, j) gives x < b+j*t and (R, j, x) gives b+j*t < x.
    result = set()
    for u, phase in anchors.items():
        for i, row in enumerate(d[W], 1):
            if k := row[KEYS.index(u)]:
                result.add((F, 4*k+phase, i))
        for i, row in enumerate(d[u], 1):
            if k := row[KEYS.index(W)]:
                result.add((R, k, 4*i+phase))
    return result


def periods(pairs):
    limits = OLD["INTERVAL"](pairs)
    if limits is not None:
        return tuple(v/4 for v in limits)


def offsets(pairs):
    return (max(i-4*j for u, i, j in pairs if u == F),
            min(j-4*i for u, i, j in pairs if u == R))


def expanded(row, bounds):
    whole = {int(u): seq for u, seq in row["full"]["bounds"].items()}
    assert set(whole) == set(KEYS)
    for u, seq in bounds.items():
        for i, (a, b) in enumerate(zip(seq, whole[u], strict=True)):
            assert b[KEYS.index(u)] == i
            assert all(x <= y for x, y in zip(a, b, strict=True))
    return whole


def reset_phase(wr):
    # Both closed endpoints admit some offset. Convex interpolation with
    # the strict interior solution at t=1 works up to either endpoint.
    for p, q in ((251, 252), (155, 154)):
        low = max(q*i-4*j*p for u, i, j in wr if u == F)
        high = min(q*j-4*i*p for u, i, j in wr if u == R)
        assert low <= high


def single_book_test(panel):
    # An independent event graph proves both extreme bounds on one blank.
    g = events(panel)
    lo, hi = brackets(g, {(R, F): 0})
    w = g[0][W, P]
    assert hi[w[58]] == 4*59 and lo[w[310]] == 4*310
    assert lo[w[2]] == 4 and hi[w[310]] == 4*311


def links(panel, bounds, fail):
    models, _ = ORD["dates"](panel)
    model = models[2]
    model[W] = list(range(4, 4*len(bounds[W])+1, 4))
    bad = ORD["violations"](bounds, model, KEYS)
    assert any(F in (u, v) for u, i, v, j in bad)
    assert all(W in (u, v) for u, i, v, j in bad)
    assert {(u, v) for u, i, v, j in bad if F not in (u, v)} == ({(B, W)} if fail else set())
    wr = constraints(bounds, {R: 1})
    assert offsets(wr) == (-3, 1)
    reset_phase(wr)
    return wr


def reversal(bounds, blank):
    # Compare W(i+1) with B(i), allowing both rate and phase to vary.
    c = constraints(bounds, {B: 0})
    before = [j-1 for u, i, j in c if u == F and i == 4*(j-1)]
    after = [i-1 for u, i, j in c if u == R and j == 4*(i-1)]
    assert max(after) < max(before)
    if blank:
        assert max(after) < min(before)
        low, high = periods(constraints(bounds, {R: 1, B: 3}))
        assert low == 1 < high
    else:
        assert min(before) < min(after)
    return min(before), min(after), min(i for i in before if i > max(after))


def common_books(groups):
    for (radius, rev), group in groups.items():
        assert len(group) == (6 if radius == 52 else 9)
        for u in (P, W):
            assert all(row[u][:2] == group[0][u][:2] for row in group)
        assert len(commonprefix([p[P][2] for p in group])) == 34
        same = commonprefix([p[W][2] for p in group])
        count = same.count(3 + group[0][W][1].index(P))
        expected = {48: 45, 50: 45, 52: 45, 56: 46, 58: 46, 60: 47, 64: 48}[radius]
        assert count == expected and len(same) == 6*count-5


def check():
    old, pair = (load(HERE / f"{stem}.json.gz") for stem in ("books", "pair"))
    select(old)
    assert set(pair) - set(old) == {
        f"{r}/{v}/{gap}/{arm}" for r in (50, 58, 64) for v in (0, 1)
        for gap in (2, 4, 6) for arm in ("three", "first_two", "blank")}
    assert set(old) & set(pair) == {key for key, row in old.items() if "full" in row}
    for key in set(old) & set(pair):
        assert old[key]["books"] == pair[key]["books"]
        a, b = old[key]["full"], pair[key]["full"]
        assert (a["stations"], a["entries"]) == (b["stations"], b["entries"])
        for u, seq in a["bounds"].items():
            assert seq == [row[:3] for row in b["bounds"][u]]

    trials = old | pair
    assert len(trials) == 120
    groups, pooled, failures = defaultdict(list), set(), Counter()
    for key, row in trials.items():
        radius, rev, gap, arm = key.split("/")
        window = int(radius), int(rev)
        panel = unpack(row)
        assert len(panel) == 19 and all(max(w) < 6 for _, _, w in panel.values())
        groups[window].append(panel)
        fail = window in {(58, 1), (60, 0), (60, 1), (64, 0), (64, 1)}
        bounds = ORD["projection"](panel, (W, P))
        pooled.update(links(panel, bounds, fail))
        if key == "64/1/6/blank":
            single_book_test(panel)
        if fail:
            triple = reversal(bounds, arm == "blank")
            if key == "60/0/2/three":
                assert triple == (6, 175, 191)
            failures[key in old, arm] += 1
        full = arm == "three" and (radius, gap) in {
            ("52", "2"), ("60", "6"), ("50", "6"), ("58", "6"), ("64", "6")}
        assert full == ("full" in row)
        if full:
            if radius == "52":
                flight(panel)
            whole = expanded(row, bounds)
            wr = links(panel, whole, fail)
            pooled.update(wr)
            both = constraints(whole, {R: 1, B: 3})
            assert (periods(both) is None) == fail
            assert offsets(both) == (-1, -1 if fail else 1)
            if fail:
                reversal(whole, False)
            print(key, "W/R", periods(wr), "both anchors", periods(both))
    common_books(groups)
    assert failures == {(legacy, arm): 6 if legacy else 9
                        for legacy in (False, True) for arm in ("blank", "first_two", "three")}
    assert {(F, 4*310+1, 311), (R, 56, 4*56+1),
            (F, 4*145+1, 146), (R, 311, 4*311+1)} <= pooled
    assert periods(pooled) == (Q(254, 255), Q(166, 165))
    print("120 trains allow equal W and R periods. 30 exclude any affine W and B pair.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
