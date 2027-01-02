"""How old is the report carried by 31? Read the pulse and three control flights."""

from collections import defaultdict
from itertools import pairwise
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parents[2]
F = run_path(str(HERE / "switch/fronts.py"))
B, R = F["B"], F["B"]["R"]
W = run_path(str(HERE / "range/read.py"))
WATCH = range(38)


def replay(flip, parts, initial):
    return F["replay"](flip, F["combine"](parts), initial)


def credits(parts, v):
    return sum(op % 8 >= 3 for part in parts for op in bytes.fromhex(part[v]))


def live(flip, loads, parts, front, full):
    inst, cold = F["instrument"](flip)
    lab = inst["LAB"]
    for reverse in (False, True):
        bank = lab["reserve"](cold, sum(loads, []))
        for grants, part in zip(loads[:-1], parts[:-1], strict=True):
            cut = inst["cut"](bank)
            lab["advance_reserved"](bank, grants, reverse=reverse)
            assert bank.settled and inst["read"](bank, cut) == part
        cut = inst["cut"](bank)
        for v in WATCH:
            assert tuple(map(int, bank.known[v])) == front[v]
        observed = {v: [] for v in WATCH}
        lab["advance_reserved"](bank, loads[-1], limit=0, reverse=reverse)
        while not bank.settled:
            before = bank.credit.copy()
            lab["advance_reserved"](bank, limit=1, reverse=reverse)
            for v in WATCH:
                if bank.credit[v] > before[v]:
                    observed[v].append(tuple(map(int, bank.known[v])))
        assert inst["read"](bank, cut) == parts[-1]
        assert all(observed[v] == full[v] for v in WATCH)


def record(flip, cold, rows, signals, native):
    slots, _, _ = R["X"]["initial"](1744, flip, R["compact"](cold))
    initial, _, _ = replay(flip, [cold], [(0, 0)] * 38)
    jobs, data = rows[0]
    setup, rounds, probe = data
    assert jobs == [[2, 1, 2]] * 2
    assert signals[:3] == [1744, flip, cold]
    prep = signals[3][0][2][0]
    assert prep == setup[::-1]
    flights = {}

    def observe(tag, start, before, word, grants):
        before_marks, _, _ = replay(flip, before, initial)
        _, full, _ = replay(flip, [word], before_marks)
        path = W["route"](R["compact"](word), start, slots)
        if grants and native:
            live(flip, grants, [*before, word], before_marks, full)
        dates = {}
        for v in WATCH:
            last = credits([cold, *before], v)
            indices = W["marks"](path, v)
            for j, (i, (x, y)) in enumerate(zip(indices, full[v], strict=True), 1):
                dates[i] = (last + j, x, y)
        flights[tag] = (path, dates, before_marks)

    observe("free", 26, prep, probe, [[34], [37], [26]])
    for row, source in [(0, 26), (8, 30)]:
        order, job, (prior, parts, _) = signals[3][row]
        assert order == [34, 37] and job == [1, 1, 5] and prior == prep
        warm, word = parts[0]
        observe(
            str(source),
            source,
            [*prep, warm],
            word,
            [[34], [37], [32, 33, 34, 35, 36] * 3 + [56 - source], [source]],
        )
    _, main, close, last = rounds[0]
    observe("close", 1, [*setup, main, close], last, None)
    assert flights["close"][0] == B["SIGNAL"]
    if native:
        m = initial
        snapshots = []
        for part in rounds:
            m, full, points = replay(flip, part[1:], m)
            snapshots.append((full, points))
        F["live"](flip, jobs, data, snapshots, workers=WATCH)
    return flights


def verify(flights):
    free, p, _ = flights["free"]
    short, s, early = flights["26"]
    close, c, _ = flights["close"]
    other, t, _ = flights["30"]
    assert (p[84], p[102]) == ((95, 104, 102), (96, 105, 102))
    assert (s[6], s[8]) == ((101, 110, 108), (102, 111, 108))
    assert free[83:104] == [
        11,
        18,
        31,
        36,
        27,
        16,
        5,
        8,
        7,
        8,
        5,
        0,
        5,
        16,
        19,
        16,
        27,
        36,
        31,
        18,
        17,
    ]
    assert short[5:10] == [11, 18, 31, 18, 17]
    assert p[85][1] == 104 and p[94][0] == 105 and p[101][1] == 105
    assert s[7][1] == early[31][0] == early[0][0] == 111
    assert c[2] == (112, 124, 120) and c[4] == (113, 124, 120)
    assert (p[55], p[61]) == ((94, 103, 100), (95, 103, 100))
    assert free[54:63] == [2, 13, 22, 35, 28, 35, 22, 13, 14]
    assert close[1:6] == [2, 13, 22, 13, 14]
    assert p[96] == (95, 105, 102) and t[14] == (101, 111, 108)
    assert p[98] == (96, 105, 102) and t[16] == (102, 111, 108)
    assert (c[15], c[17]) == ((113, 126, 122), (114, 126, 122))
    assert free[95:100] == other[13:18] == close[14:19] == [5, 16, 19, 16, 27]
    # Fixed positive costs per ordered turn. Units are arbitrary.
    costs = {(18, 31, 18): 17, (13, 22, 13): 5}

    def span(path, i, j):
        return sum(costs.get(tuple(path[k - 1 : k + 2]), 1) for k in range(i, j))

    assert span(free, 84, 102) == span(short, 6, 8) == 18
    assert span(free, 55, 61) == span(close, 2, 4) == 6
    assert span(free, 96, 98) == span(other, 14, 16) == span(close, 15, 17) == 2
    prices = {}
    uses = defaultdict(list)
    records = defaultdict(list)
    for name, (path, dates, _) in flights.items():
        for u in WATCH:
            for i, j in pairwise(W["marks"](path, u)):
                credit, x, y = dates[i]
                end, a, b = dates[j]
                assert end == credit + 1
                key = (u, end % 3, a - x, b - y)
                local = (
                    x - credit,
                    y - credit,
                    path[i - 1],
                    path[i + 1],
                    path[j - 1],
                    path[j + 1],
                )
                uses[key].append((name, i, j))
                records[key + local].append((name, i, j))
                elapsed = span(path, i, j)
                assert prices.setdefault(key, elapsed) == elapsed
    assert sum(map(len, uses.values())) == 91 and len(uses) == 86
    assert {u: len(g) for (u, *_), g in uses.items() if len(g) > 1} == {
        13: 2,
        16: 3,
        18: 2,
        25: 2,
    }
    assert len(records) == 89
    assert {k[0] for k, g in records.items() if len(g) > 1} == {16, 18}
    return prices


def check(native=False):
    both = R["load"]("echo")
    seed, cold, pair, records = R["load"]("../two")[1744 - 384]
    assert seed == 1744 and pair == [[34, 37]]
    ref = next((pre, final) for key, pre, [final] in records if key == pair[0])
    prices = None
    for flip, opening, rows in B["archive"]():
        if not flip:
            _, (setup, _, probe) = rows[0]
            assert cold == R["compact"](opening)
            assert ref == (
                [R["compact"](page) for page in setup[::-1]],
                R["compact"](probe),
            )
        flights = record(flip, opening, rows, both[int(flip)], native)
        trial = verify(flights)
        if prices is not None:
            assert prices == trial
        prices = trial
        print(
            "Reversed" if flip else "Ordinary",
            "18 detour 18 vs 2, 13 detour 6 vs 2, 16 echo 2. Native",
            native,
        )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--native"]):
        raise SystemExit("Enable assertions. Optional --native checks pauses.")
    check(bool(sys.argv[1:]))
