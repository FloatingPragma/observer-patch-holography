"""An extra reading at 110 tests a variable handling time at 79."""

from collections import Counter
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
HAND = run_path(str(HERE / "handling.py"))
THREE = run_path(str(HERE.parents[4] / "openRSI/switch/transit/intake/three/check.py"))
PREV, TEST = THREE["PREV"], THREE["TEST"]
add, reduce = HAND["add"], HAND["reduce"]
ROUND = HAND["CUT"]["ROUND"]
BUSY = {(79, -2): 1}


def books():
    panels = list(TEST["R"]["H"]["panels"]())
    original = {"A": panels[2], "B": panels[3]}
    original.update({str(v): p for v, p in TEST["extra"](original["A"])})
    prior = PREV["archive"](
        "marks", "d73dbb50af4aaab50411071d5dc321ef5cb6943ebb35a9089dc849e9f781186b"
    )
    records = PREV["archive"](
        "three/marks", "07fa795f2af4e64015cf7911d7bce11a3dd2203e910a39584b396f6227c757e2"
    )
    assert set(original) == {"A", "B", "0", "5", "14"}
    for mode in ("0", "1"):
        for key, base in original.items():
            first = prior[mode][key]
            panel = PREV["panel"](first, base, mode == "1", key)
            pred, succ, rc, edges = TEST["register"](panel)
            marks = {name: t[key] for name, t in records[mode].items()}
            THREE["census"](panel, marks, first, pred, rc)
            yield mode, key, panel[0], pred, succ, rc, edges


def increments(words, pred, rc):
    reached = THREE["R"]["reached"]
    counts = []
    for i in (15, 21, 26, 30):
        past = reached(pred, rc[110, i])
        new = reached(pred, rc[110, i+1]) - past
        if i in (26, 30):
            # No first report from a new reader can forward pre-cut credits.
            assert all((u, 0) in past for u, _ in new)
        counts.append(Counter(u for u, j in new if words[u][j][0]))
    x, d, f, z = counts
    assert f == {110: 1, 147: 2, 188: 1}
    assert z == {110: 1, 79: 2, 108: 1}
    for v in words:
        assert x[v] + d[v] + f[v] >= 3*z[v]
        assert x[v] + 2*d[v] >= 3*z[v]
    # At zero surcharge the same weights attain the four-gap bound.
    assert [12*t[110] + 8*t[108] for t in counts] == [36, 12, 12, 20]
    return counts


def strict_dates(words, pred, succ, edges, path, root, rc):
    """The extra purchase at 14. Use integer dates, with R = 4,000."""
    def price(k):
        u, v = k
        if v < 0:
            return 2000 if k == (79, -2) else 0
        change = {(147, 184): -2000, (186, 145): 2000}.get(k, 0)
        return 2000 + change + 1000*((v == 184) - (u == 184))

    offset = {x: sum(n*price(k) for k, n in f.items()) for x, f in path.items()}
    for x, y in edges:
        p = price((x[0], y[0]))
        assert p > 0 and root[x] == root[y]
        assert offset[y]-offset[x] == p + price((x[0], -HAND["width"](words, x)))

    times = ordered(pred, succ, offset, root)
    return [times[rc[110, i+1]]-times[rc[110, i]] for i in (15, 21, 26, 30)]


def ordered(pred, succ, offset, root):
    # Add component offsets until the full order, including unpriced
    # payments and intermediate issues, admits the displayed dates.
    pending = {v: len(parents) for v, parents in pred.items()}
    order = [v for v in pred if not pending[v]]
    for v in order:
        for u in succ[v]:
            pending[u] -= 1
            if not pending[u]:
                order.append(u)
    assert len(order) == len(pred)
    origin = dict.fromkeys(root.values(), 0)
    for _ in range(len(origin)+2):
        times = {}
        for v in order:
            low = max((times[u]+1 for u in pred[v]), default=0)
            if v in root:
                s = root[v]
                origin[s] = max(origin[s], low-offset[v])
                times[v] = origin[s]+offset[v]
            else:
                times[v] = low
        if all(times[x] == origin[root[x]] + offset[x] for x in root):
            break
    else:
        raise AssertionError("Incompatible component dates")
    assert all(times[v] > times[u] for v in pred for u in pred[v])
    return times


def check(key, words, pred, succ, rc, edges):
    counts = increments(words, pred, rc)
    path, root, basis = HAND["forest"](words, edges)

    def gap(u, i):
        x, y = rc[u, i], rc[u, i+1]
        assert root[x] == root[y]
        assert HAND["width"](words, x) == HAND["width"](words, y) == 1
        return add(path[y], path[x], -1)

    for u, i in ((110, 21), (33, 86), (145, 19), (186, 7)):
        assert not reduce(add(gap(u, i), add(ROUND, BUSY), -1), basis)
    assert not reduce(add(gap(110, 15), ROUND, -3), basis)
    assert not reduce(add(gap(110, 30), ROUND, -2), basis)
    assert bool(reduce(BUSY, basis)) == (key == "14")
    if key == "14":
        assert len(edges) == 4699
        assert not reduce(add(add(gap(110, 26), BUSY), ROUND, -1), basis)
        times = strict_dates(words, pred, succ, edges, path, root, rc)
        assert times == [12000, 6000, 2000, 8000]
        fit = [6000*t[110] + 2000*t[108] for t in counts]
        assert fit == [12000, 6000, 6000, 8000]
        best = [F(6*t[110]+4*t[79]+6*t[108], 11) for t in counts]
        assert best == [F(36, 11), F(18, 11), F(6, 11), F(20, 11)]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for mode, name, *data in books():
        check(name, *data)
        print("Priority", mode, "purchase", name, "pass")
    print("Three intervals can agree at 14. Four force at least 1/11 error.")
