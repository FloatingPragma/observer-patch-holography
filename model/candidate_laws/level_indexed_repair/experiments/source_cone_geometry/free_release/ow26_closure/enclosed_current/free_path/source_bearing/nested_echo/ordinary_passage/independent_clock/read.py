"""Place a passive observer's numbered receipts against the three arrivals at observer 35."""

from collections import defaultdict
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
READ = run_path(str(HERE.parent / "read.py"))


def records():
    stock, _, roster, _, _ = READ["PREP"]["survey"]()
    books = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))["passage"]
    path, collisions, sent, arrived = READ["decode"](books, stock, roster)
    assert not collisions and len(path[9]) == 36 and len(path[35]) == 33
    graph = defaultdict(set)
    receipts = defaultdict(list)
    for home, tape in books["books"].items():
        u = int(home)
        for j, op in enumerate(bytes.fromhex(tape), 1):
            graph[u, j]
            if j > 1:
                graph[u, j-1].add((u, j))
            if op >= 3:
                receipts[u].append((u, j))
    for e, (i, _) in sent.items():
        u, v, _ = e
        graph[u, i].add((v, arrived[e][0]))
    target = tuple((35, arrived[u,35,1][0]) for u in (52,56)) + ((35, arrived[18,35,2][0]),)
    assert target == tuple(receipts[35][1:4]) == ((35,4),(35,6),(35,8))
    return graph, receipts, target


def futures(graph):
    def future(start):
        seen = set()
        stack = list(graph[start])
        while stack:
            page = stack.pop()
            if page not in seen:
                seen.add(page)
                stack.extend(graph[page])
        assert start not in seen
        return seen
    return {start: future(start) for start in graph}


def brackets(reach, marks, target):
    return [(max((j for j, page in enumerate(marks, 1) if t in reach[page]), default=None),
             min((j for j, page in enumerate(marks, 1) if page in reach[t]), default=None))
            for t in target]


def verify_assignments(graph, receipts, target, records):
    events = sorted(graph)
    expected = [(1,1,0,1), (0,1,0,1), (0,0,1,1), (0,0,0,1), (1,2,1,4)]
    assert len(records) == len(expected)
    for index, (record, measured) in enumerate(zip(records, expected)):
        scale = record["scale"]
        values = record["dates"]
        assert type(scale) is int and scale > 0
        assert len(values) == len(events) and all(type(v) is int for v in values)
        dates = dict(zip(events, values))
        strict = index == 4
        for before, future in graph.items():
            for later in future:
                difference = dates[later] - dates[before]
                assert difference > 0 if strict else difference >= 0
        for home, marks in receipts.items():
            if home == 35:
                continue
            intervals = {dates[b] - dates[a] for a,b in zip(marks,marks[1:])}
            assert len(intervals) <= 1
        def interval(a, b):
            return dates[b] - dates[a]
        p = interval(*receipts[56])
        first = interval(*target[:2])
        second = interval(*target[1:])
        q = interval(*receipts[52][1:3])
        assert (p, first, second, q) == tuple(scale*x for x in measured)
        slacks = (p, first-p, second, q-first-second)
        if strict:
            assert slacks == (scale,)*4
        else:
            assert slacks == tuple(scale*int(i == index) for i in range(4))


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    graph, receipts, target = records()
    reach = futures(graph)
    assert len(graph) == 138 and len(receipts) == 38
    chain = [receipts[52][1], target[0], receipts[56][0], receipts[37][0],
             receipts[37][1], receipts[56][1], target[1], target[2], receipts[52][2]]
    assert all(b in reach[a] for a,b in zip(chain, chain[1:]))
    panel = {home: brackets(reach, marks, target) for home, marks in receipts.items() if home != 35}
    assert len(panel) == 37
    # Home 33 receives the pilot after the three arrivals. Two 79 receipts
    # bracket the whole triple. Neither observer supplies a mark between B and C.
    assert panel[33] == [(None,1)]*3
    assert panel[79] == [(1,2)]*3
    enclosed = []
    for home, marks in receipts.items():
        if home == 35:
            continue
        for i, (a, b) in enumerate(zip(marks, marks[1:]), 1):
            if a in reach[target[1]] and target[2] in reach[b]:
                enclosed.append((home, i))
    assert not enclosed
    verify_assignments(graph, receipts, target,
                       json.loads(gzip.decompress((HERE / "witnesses.json.gz").read_bytes())))
    # Without the purchased pilot there are no arrivals at 35 from 52 or 56.
    all_arms = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    stock, _, roster, _, _ = READ["PREP"]["survey"]()
    blank, choices, _, arrived = READ["decode"](all_arms["blank"], stock, roster)
    assert len(blank[9]) == 36 and not choices
    assert (52,35,1) not in arrived and (56,35,1) not in arrived
    print("Checked every signed page and all 37 other receipt clocks on the unchanged flight. "
          "Home 56 brackets a complete local interval inside the first gap. Home 52 brackets "
          "both gaps in one local interval. No other single clock completes a full interval "
          "inside the second gap.")
    print("Exact positive cone: 0 < P < A < A+B < Q. At fixed k=Q/P the attainable "
          "second/first ratio is (0,k-1). All k>1 and both signs occur without another calibration.")


if __name__ == "__main__":
    main()
