"""Can dated entries elsewhere resolve 233's middle stop?"""

from collections import deque
from fractions import Fraction as F
from math import lcm
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
L = run_path(str(HERE / "launch.py"))
SHIFT = F(90, 91)


def rates(key):
    # Choose a starting delay assignment using the strict m = 7 certificates.
    (case,) = ((c, p) for c, p in L["prices"]()[key].items() if c[1] == 50 and c[4])
    params, changes = case
    fraction = F(1, params[4])

    def rate(u, v):
        listed = F(changes.get((u, v), L["REC"]["UNIT"]), L["REC"]["UNIT"])
        return (fraction + (1 - fraction) * listed) / 2 + F(99, 200) * (
            (u == 280) - (v == 280)
        )

    return rate


def dates(pred, edges, rate, event):
    # Construct one strict assignment with extra room before this single stop.
    # Integer denominators are bookkeeping for exact rational inequalities.
    values = {(a[0], b[0]): rate(a[0], b[0]) for a, b in edges}
    unit = 10000 * lcm(SHIFT.denominator, *(v.denominator for v in values.values()))
    graph = {e: [] for e in pred}
    for a, b in edges:
        d = int(unit * values[a[0], b[0]])
        graph[a].append((b, d))
        graph[b].append((a, -d))
    for b, parents in pred.items():
        margin = 1 + (int(unit * SHIFT) if b == event else 0)
        for a in parents:
            graph[a].append((b, margin))
    lower = dict.fromkeys(pred, 0)
    pending = deque(pred)
    queued = set(pred)
    steps = 0
    while pending:
        a = pending.popleft()
        queued.remove(a)
        steps += 1
        assert steps <= len(pred) ** 2
        for b, weight in graph[a]:
            if lower[b] < lower[a] + weight:
                lower[b] = lower[a] + weight
                if b not in queued:
                    pending.append(b)
                    queued.add(b)
    return {a: F(v, unit) for a, v in lower.items()}, values


def compare(panel, key):
    pred, _, rc, edges, _ = L["EDGE"]["expanded"](panel)
    event = rc[233, 4]
    links = [(a, b) for a, b in edges if (a[0], b[0]) in ((280, 233), (233, 186))]
    assert len(links) == 2 and set(links) == {(rc[280, 3], event), (event, rc[186, 11])}
    assert (rc[233, 3], rc[280, 2]) in edges
    original, values = dates(pred, edges, rates(key), event)
    assert values[280, 233] == F(199, 200)
    for shift, i, j in ((0, 65, 26), (SHIFT, 56, 35)):
        book = original.copy()
        book[event] -= shift
        cost = values.copy()
        cost[280, 233] -= shift
        cost[233, 186] += shift
        assert min(cost.values()) > 0
        assert all(book[a] < book[b] for b in pred for a in pred[b])
        assert all(book[b] - book[a] == cost[a[0], b[0]] for a, b in edges)

        def gap(u, a, b, book=book):
            return book[rc[u, b]] - book[rc[u, a]]

        assert gap(110, 21, 22) == 1
        assert gap(233, 3, 4) == gap(280, 2, 3) + cost[233, 280] + cost[280, 233]
        for u, a, b, c in ((149, 16, 19, 22), (186, 9, 12, 15), (233, 3, 5, 6)):
            assert gap(u, a, b) == 10 and gap(u, b, c) == F(650, 7)
        counts = [221, i, j, 845]
        assert [gap(233, t, t + 1) * F(91, 10) for t in range(2, 6)] == counts
        assert all(n % 3 == 2 for n in counts)
        assert gap(233, 3, 4) / gap(233, 3, 5) == (F(8, 13) if shift else F(5, 7))
    return len(pred), len(edges)


def check():
    assert F(5, 7) - F(8, 13) > 2 * F(4, 100)
    assert F(91, 180) * SHIFT == F(1, 2)
    assert 10 - F(65, 7) == F(5, 7) and 10 - F(122, 13) == F(8, 13)
    panels = list(L["TEST"]["R"]["H"]["panels"]())
    assert len(panels) == 8
    for i in (2, 6):
        for j, key in enumerate("AB"):
            print(i + j, key, compare(panels[i + j], key))
    print("One stop gives 5/7 or 8/13. All other dates and all three sectors agree.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
