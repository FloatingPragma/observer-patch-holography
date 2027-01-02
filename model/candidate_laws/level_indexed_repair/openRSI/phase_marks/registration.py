"""A causal registration control and the two-unit stop after entry 114."""

from graphlib import TopologicalSorter
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "relay_delay.py"))
IDS = R["IDS"]
T = R["T"]
DIGEST = "015d61c2152ac278b51e9b632c46aefff0b5def893b2bace691973cdee08e5dc"
UNIT = 10_000


def dates(trials, marks):
    """Extend the anchors to both complete books before catch-up."""
    common = R["common_prefixes"](trials)
    assert len(common) == 230 and (38, 23, 6) in common
    graph, fixed, nodes = {}, {}, []
    # Vertices are dispatches, except one separate H registration.
    deferred = (2, 38, 23, 6)
    for i, (w, names) in enumerate(trials):
        key = {e: (-1 if name in common else i, *name) for e, name in names.items()}
        if i:
            assert names[23, 83] == (38, 23, 6)
            key[23, 83] = deferred
            graph[deferred] = {key[38, 34]}
        nodes.append(key)
        for u, seq in w.items():
            for j in range(1, len(seq) + 1):
                earlier = graph.setdefault(key[u, j], set())
                if j > 1:
                    earlier.add(key[u, j - 1])
        for u, j in zip(IDS, marks, strict=True):
            if u != 10:
                graph[key[10, 114]].add(key[u, j])
                if (u, j + 1) in key:
                    graph[key[u, j + 1]].add(key[10, 114])
        end, gap = (118, 73) if i else (115, 40)
        for j, v in enumerate(w[10], 1):
            if j <= 114:
                t = 4 * (j - 111)
            elif j >= end:
                t = gap + 10 * (j - end)
            else:
                t = 12 + 11 * (j - 114)
            s = t * UNIT - (v > 0)
            assert fixed.setdefault(key[10, j], s) == s
        fixed[key[23, 78]] = UNIT - 1
        fixed[key[38, 34]] = 35 * UNIT - 2
    fixed[deferred] = 78 * UNIT - 1
    anchors = sorted(fixed, key=fixed.get)
    for a, b in zip(anchors, anchors[1:]):
        graph[b].add(a)
    order = list(TopologicalSorter(graph).static_order())
    assert len(order) == 239 + 371 - len(common) + 1
    times = {}
    last = min(fixed.values()) - UNIT
    for node in order:
        t = fixed.get(node, last + 4)
        assert t >= last + 4
        times[node] = last = t
    return [
        {
            (u, j): times[node] + (w[u][j - 1] > 0 and node != deferred)
            for (u, j), node in key.items()
        }
        for (w, _), key in zip(trials, nodes, strict=True)
    ]


def verify(trials, marks, times):
    """Read times as proposed instrument readings. Check every flight."""
    dispatches = []
    for i, ((w, names), t) in enumerate(zip(trials, times, strict=True)):
        for u, seq in w.items():
            assert all(t[u, j] < t[u, j + 1] for j in range(1, len(seq)))
        sent = {k: t[e] for e, k in names.items() if e[0] == k[0]}
        dispatches.append(sent)
        # A raw arrival is one subunit after dispatch. Hold the return only
        # if 10's next ticket has already reached the same receiver.
        raw = sent[38, 23, 6] + 1
        trigger = sent[10, 23, 31] + 1
        assert raw == 35 * UNIT - 1 and (trigger < raw) == bool(i)
        for e, k in names.items():
            if e[0] == k[1]:
                wait = 43 * UNIT if k == (38, 23, 6) and trigger < raw else 0
                assert t[e] == sent[k] + 1 + wait
        end, stop = (118, 83) if i else (115, 81)
        assert t[10, 111] == 0 and t[10, 114] == 12 * UNIT
        assert t[10, end] == (73 if i else 40) * UNIT
        assert t[10, end] - t[23, 82] == t[10, 111] - t[23, 77] == 1
        assert t[23, 78] - t[23, 77] == UNIT
        assert t[23, stop] - t[23, 82] == (5 if i else -5) * UNIT
        assert t[38, 34] - t[38, 31] == 34 * UNIT - 2
        assert t[10, end] - t[10, 117 if i else 114] == 28 * UNIT
    low, high = times
    for k in R["common_prefixes"](trials):
        assert dispatches[0][k] == dispatches[1][k]
    for u, j in zip(IDS, marks, strict=True):
        assert all(low[u, k] == high[u, k] for k in range(1, j + 1))
    assert high[10, 117] - high[10, 114] == 33 * UNIT > low[10, 115] - low[10, 114]
    print("230 common dispatches, one registration held by 43, tau 33 > Q 28")


def two_units(key, marks, trial, low):
    n, before, after = trial
    assert n == 2 and all(b.startswith(a) for a, b in zip(before, after, strict=True))
    w, final = [T["decode"](key, raw) for raw in (before, after)]
    for u, j in zip(IDS, marks, strict=True):
        assert w[u][:j] == low[u][:j]
    assert w[10][110:117] == (23, -3, -23, -42, -3, -23, 23)
    assert 1 + 66 + sum(1 if v > 0 else -1 for v in w[10][:114]) == 1
    assert marks[IDS.index(23)] == 79 and w[23][79:83] == (-40, 10, -10, 38)
    names = R["tickets"](w)[0]
    assert names[23, 81] == names[10, 116] == (10, 23, 31)
    assert names[23, 83] == names[38, 34] == (38, 23, 6)
    assert w[23][79:].count(10) == 1 and w[23][81:].count(10) == 0
    assert marks[IDS.index(3)] == 69
    assert low[3][69:] == (-8, 10, -10, 8, -42)
    assert w[3][69:] == (-8, 10, -10, 10, -42, 8, -8)
    assert w[10][114:120] == (-3, -23, 23, 3, -42, -3)
    assert names[3, 71] == names[10, 115]
    assert names[3, 72] == names[10, 118]
    assert names[3, 73] == names[10, 120]
    other = R["tickets"](low)[0]
    assert low[10][114:116] == (23, -3)
    assert other[3, 71] == other[10, 116]
    assert other[3, 70] == names[3, 70]
    assert w[40].count(23) == 14 and final[40].count(23) == 22
    windows = [
        R["METER"]["E"]["window"](final, (40, 23, 10), i, i + 3)
        for i in range(1, 22, 3)
    ]
    assert all(a < b for a, b in windows)
    assert all(b < c for (_, b), (c, _) in zip(windows, windows[1:]))
    assert windows[4] == (111, 132)
    print("Two units, 23 counts 1 vs 0, windows after catch-up", windows)


def check():
    ((key, marks, trials),) = T["load"](HERE / "delay_trials.json.gz", DIGEST)
    assert key == [True, 0, 0, 0, 113, 118]
    assert marks == [12, 32, 20, 32, 79, 114, 69, 26]
    low, high = [T["decode"](key, trials[i][1]) for i in (0, 37)]
    pair = [(low, R["check_path"](low, False)), (high, R["check_path"](high, True))]
    verify(pair, marks, dates(pair, marks))
    two_units(key, marks, trials[2], low)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
