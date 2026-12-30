"""Count actual emitter marks strictly between two reflector entries in every journal ordering."""

from graphlib import TopologicalSorter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SOURCE = run_path(str(HERE.parent / "read.py"))


def reachable(start, edges):
    done = set()
    waiting = list(edges[start])
    while waiting:
        n = waiting.pop()
        if n not in done:
            done.add(n)
            waiting.extend(edges[n])
    return done


def certificate(order, marks, first, last, a, b):
    """Put both events in the selected gaps, then check every original edge."""
    graph = {v: set(p) for v, p in order.items()}
    for event, gap in ((first, a), (last, b)):
        if gap:
            graph[event].add(marks[gap - 1])
        if gap < len(marks):
            graph[marks[gap]].add(event)
    schedule = list(TopologicalSorter(graph).static_order())
    rank = {v: i for i, v in enumerate(schedule)}
    assert len(rank) == len(order)
    assert all(rank[p] < rank[n] for n, ps in order.items() for p in ps)
    assert (
        sum(rank[m] < rank[first] for m in marks),
        sum(rank[m] < rank[last] for m in marks),
    ) == (a, b)
    assert sum(rank[first] < rank[m] < rank[last] for m in marks) == b - a


def solve(order, marks, first, last):
    outward = {n: set() for n in order}
    for n, ps in order.items():
        for p in ps:
            outward[p].add(n)
    assert last in reachable(first, outward)
    bins = []
    for node in (first, last):
        before = reachable(node, order)
        after = reachable(node, outward)
        lower = max((i for i, m in enumerate(marks, 1) if m in before), default=0)
        upper = min(
            (i - 1 for i, m in enumerate(marks, 1) if m in after), default=len(marks)
        )
        bins.append((lower, upper))
    (a0, a1), (b0, b1) = bins
    witnesses = {}
    for a in range(a0, a1 + 1):
        for b in range(max(b0, a), b1 + 1):
            witnesses.setdefault(b - a, (a, b))
    assert witnesses and set(witnesses) == set(
        range(min(witnesses), max(witnesses) + 1)
    )
    for k in {min(witnesses), 300, max(witnesses)} & witnesses.keys():
        certificate(order, marks, first, last, *witnesses[k])
    return tuple(bins), min(witnesses), max(witnesses)


def run(row, chart, quiet, occupied):
    b, c, e, de, dc, sham = row["homes"]
    events, pairs, order = SOURCE["OPT"]["books"](row["prior"], row["words"], chart)
    marks = {e: [], c: []}
    for kind, p, q, i, j in row["retired"]:
        if kind == "clock" and (p, q) in ((de, e), (dc, c)):
            assert pairs[p, i] == (q, j)
            marks[q].append((q, j))
    assert all(group == sorted(group) and len(group) == 313 for group in marks.values())
    if quiet:
        assert not row["science"]
        k = 4 if occupied else 10
        first, last = marks[c][k - 1], marks[c][k + 300 - 1]
        assert sum(first < n <= last for n in marks[c]) == 300
        assert sum(first < n < last for n in marks[c]) == 299
    else:
        gates = []
        received = []
        for kind, p, q, i, j in row["science"]:
            if kind in ("reply", "reply2"):
                assert (p, q) == (c, e) and pairs[p, i] == (q, j)
                assert events[p, i] // 8 & 24 == 24
                gates.append((p, i))
                received.append((q, j))
        first, last = gates
        assert sum(first < n < last for n in marks[c]) == 300
        assert sum(received[0] < n < received[1] for n in marks[e]) == 300
    return solve(order, marks[e], first, last)


def main():
    records = SOURCE["M"]["load"](HERE.parent / "paired.json.gz")
    assert records["14"]["trials"] == records["18"]["trials"]
    for width, panel in records.items():
        for prep in ("blank", "direct"):
            for name, row in panel["trials"][prep]["continuation"].items():
                arm, mode = name.split("/")
                quiet = mode == "idle"
                occupied = arm in ("early", "late")
                ans = run(row, panel["roster"], quiet, occupied)
                if quiet:
                    assert ans == (((0, 313), (0, 313)), 0, 313)
                else:
                    i = 3 if occupied else 9
                    assert ans == (((i, i + 1), (i + 300, i + 301)), 299, 301)
                if width == "14":
                    print(
                        name,
                        "E marks before each endpoint; attainable E count interval",
                        ans,
                    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
