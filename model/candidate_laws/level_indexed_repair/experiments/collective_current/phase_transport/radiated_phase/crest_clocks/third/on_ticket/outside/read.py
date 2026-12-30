"""Audit all continuations and compare narrow, widened and whole-window orders."""

from collections import Counter
from fractions import Fraction as Q
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "order.py"))
F, R, B, P = (LAB[k] for k in ("F", "R", "B", "P"))
CLOCKS = tuple(LAB["CLOCKS"])
INTERVAL = run_path(str(HERE.parent / "chronology.py"))["interval"]


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def precedences(bounds, u, v):
    # Rename the two clocks to the parent reader's first and second slot.
    return {(name, row[CLOCKS.index(s)], i)
            for s, d, name in ((u, v, F), (v, u, R))
            for i, row in enumerate(bounds[d], 1) if row[CLOCKS.index(s)]}


def verify_prefix(panel, key, old, transfer):
    radius, rev, gap, arm = key.split("/")
    if radius == "52":
        record = old[f"{rev}/{gap}/{arm}/plain"]
        for u, w in record["cuts"]["zero"].items():
            assert bytes.fromhex(w) == panel[int(u)][2]
        prefix = record["books"]
    else:
        record = transfer[key + "/prompt"]
        prefix = record["books"]
    for u, w in prefix.items():
        near, order, word = panel[int(u)]
        assert [near, order] == record["chart"][u]
        assert word.startswith(bytes(t % 8 for t in bytes.fromhex(w)))


def buyer_ticks(panel):
    def head(u, v, stop, incoming):
        near, order, w = panel[u]
        t = order.index(v) + 3 if incoming else near.index(v)
        assert w[stop-1] == t
        return w[:stop].count(t)

    # The five priced first deliveries start at F 47 and end at B 54.
    assert head(B, F, 42, True) == 7
    assert head(B, F, 43, False) == head(F, B, 44, True) == 8
    assert head(F, B, 54, False) == head(B, F, 54, True) == 9


def witness(panel):
    def entry(u, n):
        near, order, word = panel[u]
        t = word[n-1]
        return (near[t] if t < 3 else -order[t-3]), word[:n].count(t)

    for i, start, end in ((264, 1581, 1592), (268, 1605, 1618)):
        assert entry(F, start) == (-P, i)
        assert entry(F, start+1) == (R, i)
        assert entry(R, end) == (-F, i)
    assert entry(R, 1600) == (-F, 265)
    route = [(R, 1600), (62739, 1611), (63116, 1609),
             (63119, 1596), (P, 1585), (F, 1589)]
    for (u, a), (v, b) in zip(route, route[1:]):
        dest, k = entry(u, a+1)
        assert dest == v and entry(v, b) == (-u, k)
    assert entry(F, 1589) == (-P, 265)
    for skip in ((63116,), (63119,), LAB["WITNESSES"]):
        view = {u: panel[u] for u in panel if u not in skip}
        assert INTERVAL(precedences(LAB["projection"](view), F, R)) is not None


def bracketed(bounds, model):
    # Count direct causal brackets at the immediately neighbouring R/B
    # dates in the chosen convention. No nearest-date assumption in the order.
    previous, following = {}, {}
    for u in (R, B):
        for i, t in enumerate(model[u], 1):
            previous[t+1] = (u, i)
            following[t-1] = (u, i)
    hits = 0
    for i, t in enumerate(model[F], 1):
        if t in previous and t in following:
            p, j = previous[t]
            q, k = following[t]
            hits += (bounds[F][i-1][CLOCKS.index(p)] >= j and bounds[q][k-1][0] >= i)
    return hits


def check():
    data = load(HERE / "books.json.gz")
    old = load(HERE.parent / "survey.json.gz")
    transfer = load(HERE.parent / "transfer.json.gz")
    assert set(data) == {"/".join((str(rad), str(rev), str(gap), arm))
                         for rad in (48, 52, 56, 60) for rev in (0, 1)
                         for gap in ((2, 4) if rad == 52 else (2, 4, 6))
                         for arm in ("three", "first_two", "blank")}
    results = Counter()
    ratios = set()
    wide = {}
    for key, row in data.items():
        panel = {int(u): (near, order, bytes.fromhex(w))
                 for u, (near, order, w) in row["books"].items()}
        assert len(panel) == 19 and all(max(w) < 6 for _, _, w in panel.values())
        verify_prefix(panel, key, old, transfer)
        if key in ("52/0/2/three", "52/1/2/three"):
            buyer_ticks(panel)
        if key == "52/0/2/three":
            witness(panel)
        bounds = LAB["projection"](panel)
        models, missed = LAB["dates"](panel)
        bad = [LAB["violations"](bounds, model) for model in models]
        assert not bad[2] and len(bad[1]) == missed
        assert all(t.denominator == 1 for t in models[2][F])
        assert all(u == B and v == F and k == n+1 for u, n, v, k in bad[1])
        rates = precedences(bounds, R, B)
        ratios.update(rates)
        fr = INTERVAL(precedences(bounds, F, R))
        fb = INTERVAL(precedences(bounds, F, B))
        result = (fr is None, fb is None, bool(bad[0]), bool(bad[1]))
        results[key[:4], result] += 1
        if "full" in row:
            full = row["full"]
            expanded = {int(u): seq for u, seq in full["bounds"].items()}
            for u, seq in bounds.items():
                for a, b in zip(seq, expanded[u], strict=True):
                    assert len(b) == 3 and all(i <= j for i, j in zip(a, b, strict=True))
            assert not LAB["violations"](expanded, models[2])
            assert INTERVAL(precedences(expanded, F, R)) == fr
            assert INTERVAL(precedences(expanded, F, B)) == fb
            if key == "52/1/2/three":
                assert fr == (Q(272, 273), Q(1))
            rates = precedences(expanded, R, B)
            ratios.update(rates)
            wide[key] = (full["stations"], full["entries"], len(bounds[F]),
                         bracketed(expanded, models[2]))
            print(key, wide[key], "R and B", INTERVAL(rates))
    assert wide == {
        "52/0/2/three": (9212, 3373482, 273, 226),
        "52/1/2/three": (10588, 3827446, 283, 225),
        "60/0/6/three": (12056, 4585915, 298, 241),
        "60/1/6/three": (13626, 5029051, 304, 249),
    }
    assert INTERVAL(ratios) == (Q(301, 302), Q(303, 302))
    assert len(results) == 8
    for (window, flags), count in results.items():
        radius, rev = map(int, window.split("/"))
        assert count == (6 if radius == 52 else 9)
        assert flags == (not rev and radius != 60, radius == 60,
                         radius == 52 or (not rev and radius < 60), radius == 60)
    print("All 66 admit the local gap reading. Common B period in R units", INTERVAL(ratios))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
