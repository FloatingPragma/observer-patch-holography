"""Reconcile paid books, then reconstruct the tetrahedron from six measured ranges."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from graphlib import TopologicalSorter
from itertools import combinations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SURVEY = run_path(str(HERE.parent / "read.py"))
PAYMENTS = SURVEY["NATIVE_RECORDS"]
load = SURVEY["load"]


def reconcile(panel, state, shot):
    after, _ = PAYMENTS["discharge"](panel, state, shot)
    sites = panel["sites"]
    assert after.stock == state.stock and shot["units"] == shot["loss"]
    # Each inward record must follow its numbered payment at the other home.
    # Also check spendable stock at each prefix on the observer's local book.
    graph = TopologicalSorter()
    issued, received = defaultdict(list), defaultdict(list)
    for u in sites:
        funds = 1 + (shot["units"] if u == shot["payer"] else 0)
        words = bytes.fromhex(shot["words"][str(u)])
        for j, op in enumerate(words):
            evt = (u, j)
            if j:
                graph.add(evt, (u, j - 1))
            else:
                graph.add(evt)
            if op < 3:
                assert funds > 1
                funds -= 1
                v = panel["doors"][str(u)][op]
                issued[u, v].append(evt)
            else:
                v = panel["incoming"][str(u)][op - 3]
                received[v, u].append(evt)
                funds += 1
        assert funds == 1
    for edge, sends in issued.items():
        if edge[1] != panel["sink"]:
            for a, b in zip(sends, received[edge], strict=True):
                graph.add(b, a)
    order = list(graph.static_order())
    assert len(order) == sum(len(w) // 2 for w in shot["words"].values())
    return tuple(after.debit[u] for u in sites), tuple(after.hand[u] for u in sites)


def tetrahedron(squares, interior):
    # Use the three edge displacements from 0 as a coordinate basis.
    def d(i, j):
        return Q(0) if i == j else squares[tuple(sorted((i, j)))]

    gram = [[(d(0, i) + d(0, j) - d(i, j)) / 2 for j in (1, 2, 3)] for i in (1, 2, 3)]
    a, b, c = gram[0]
    _, e, f = gram[1]
    _, _, h = gram[2]
    determinant = a * (e * h - f * f) - b * (b * h - f * c) + c * (b * f - e * c)
    assert a > 0 and a * e - b * b > 0 and determinant > 0
    volume_squared = determinant / 36
    # Midpoint quadrilateral spans half each of the two opposite edges.
    i, j = interior
    a, b = sorted({0, 1, 2, 3} - set(interior))
    dot = (d(i, b) + d(j, a) - d(i, a) - d(j, b)) / 2
    area_squared = (d(i, j) * d(a, b) - dot * dot) / 16
    return area_squared, volume_squared


def compare(key, panel, cases, records, history):
    moves, paths = SURVEY["transitions"](panel, records)
    recurrent, _ = SURVEY["partition"](panel, moves)
    sites = panel["sites"]
    last = SURVEY["chronology"](panel, history, moves, paths, recurrent)
    for leaf in sites[1:]:
        SURVEY["boundary"](panel, recurrent, leaf, last)
    zero = dict.fromkeys(sites, 0)
    pairs = list(combinations(range(4), 2))
    target = {pair: (Q(5, 9) if pair[0] == 0 else Q(2, 3)) for pair in pairs}
    controls = defaultdict(Counter)
    price_classes = defaultdict(set)
    held_cuts = defaultdict(set)
    directions = {}
    for name, purchases in cases.items():
        at = tuple(map(int, name))
        inside = at in recurrent
        state = PAYMENTS["State"](
            dict(zip(sites, at, strict=True)), dict.fromkeys(sites, 1), zero, zero
        )
        assert set(purchases) == {"17", "18"}
        for k in (17, 18):
            costs = []
            ends = []
            for u, shot in zip(sites, purchases[str(k)], strict=True):
                assert (shot["payer"], shot["units"]) == (u, k)
                paid, end = reconcile(panel, state, shot)
                # Check an independent forecast from individual donor permits.
                repeat = at
                for _ in range(k):
                    repeat = moves[repeat][u]
                assert repeat == end
                costs.append(paid)
                ends.append(end)
            metric = {
                (i, j): Q(costs[i][i] + costs[j][j] - costs[i][j] - costs[j][i], 3 * k)
                for i, j in pairs
            }
            group = (inside, k)
            controls[group]["all six prices match"] += metric == target
            controls[group]["restoring donors"] += ends.count(at)
            price_classes[group].add(tuple(metric.values()))
            directions[name, k] = tuple(costs), tuple(ends)
            if inside and k == 18:
                assert metric == target and ends == [at] * len(sites)
                # Full turns make the incoming balance exact at finite cost.
                for donor, paid in zip(sites, costs, strict=True):
                    turns = dict(zip(sites, (t // 3 for t in paid), strict=True))
                    assert all(t % 3 == 0 for t in paid)
                    for u in sites:
                        working = [v for v in panel["doors"][str(u)] if v in sites]
                        assert 3 * turns[u] - sum(turns[v] for v in working) == k * (
                            u == donor
                        )
                for leaf in (1, 2, 3):
                    area2, volume2 = tetrahedron(metric, (0, leaf))
                    assert area2 == Q(5, 216) and volume2 == Q(1, 18) ** 2
                    # Permuting the two inside and the two outside vertices
                    # across the cut exchanges the two halves, with |det|=1.
                    assert volume2 / 4 == Q(1, 36) ** 2
                    crosses = panel["doors"]["0"][last[at][0]] != sites[leaf]
                    held_cuts[leaf, crosses].add((area2, volume2))
    assert set(tuple(map(int, s)) for s in cases) == moves.keys()
    assert len(held_cuts) == 6 and len(set.union(*held_cuts.values())) == 1
    reference = directions["".join(map(str, min(recurrent))), 18][0]
    shifts = set()
    for name in cases:
        costs, _ = directions[name, 18]
        corrections = {
            tuple(x - y for x, y in zip(actual, ideal, strict=True))
            for actual, ideal in zip(costs, reference, strict=True)
        }
        assert len(corrections) == 1
        shifts.update(corrections)
    assert len(shifts) == 8 and (0, 0, 0, 0) in shifts
    assert {
        (g): (
            controls[g]["all six prices match"],
            len(price_classes[g]),
            controls[g]["restoring donors"],
        )
        for g in controls
    } == {
        (True, 18): (54, 1, 216),
        (True, 17): (0, 21, 0),
        (False, 18): (27, 1, 0),
        (False, 17): (0, 12, 0),
    }
    print(
        key, "settings matching all six / distinct metrics / restoring donor purchases"
    )
    for group in sorted(controls):
        row = controls[group]
        print(
            group,
            row["all six prices match"],
            len(price_classes[group]),
            row["restoring donors"],
        )
    return directions


def main():
    cases = load(HERE / "books.json.gz")
    records = load(HERE.parent / "books.json.gz")
    history = load(HERE.parent / "cycles.json.gz")
    panels = load(HERE.parents[3] / "books.json.gz")
    assert (
        cases.keys()
        == records.keys()
        == history.keys()
        == panels.keys()
        == {"1477/0", "1477/1", "2026/0", "2026/1"}
    )
    reference = None
    for key in sorted(cases):
        directions = compare(key, panels[key], cases[key], records[key], history[key])
        if reference is None:
            reference = directions
        else:
            assert directions == reference
    print(
        "All three cuts: area squared 5/216, total volume 1/18, interior half 1/36 on every recurrent setting."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
