"""Cancel source and sink energies on the surveyed graph and check the four paid paths."""

import argparse
from collections import deque
from fractions import Fraction as F
import gzip
from heapq import heappop, heappush
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
TOMO = runpy.run_path(str(HERE.parent / "read.py"))
DESIGN = TOMO["DESIGN"]
GATE = 5


def shortest(graph, start, stop, excluded=None):
    queue = deque([(start,)])
    seen = {start, excluded}
    while queue:
        path = queue.popleft()
        if path[-1] == stop:
            return path
        for v in graph[path[-1]]:
            if v not in seen:
                seen.add(v)
                queue.append((*path, v))
    raise AssertionError("Disconnected control")


def programmes():
    survey = DESIGN["JUNCTION"]["survey"](DESIGN["calibration"]()["ordinary"])
    graph = {i: sorted(v for v in nbr if v is not None) for i, nbr in enumerate(survey)}
    result = {}
    for u, neighbours in graph.items():
        if len(neighbours) != 2:
            continue
        a, b = neighbours
        assert all(len(graph[i]) == 3 for i in (a, b, GATE))
        paths = [(u, a), (u, b), shortest(graph, GATE, a), shortest(graph, GATE, b)]
        # A fifth path shares the very same source and sink as the first.
        paths.append((u, *shortest(graph, b, a, excluded=u)))
        result[u] = paths
    return graph, result


def price(graph, weights, start, stop, blocked=None):
    queue, seen = [(F(0), start)], {blocked}
    while queue:
        total, u = heappop(queue)
        if u == stop:
            return total
        if u not in seen:
            seen.add(u)
            for v in graph[u]:
                if v not in seen:
                    heappush(queue, (total + weights[DESIGN["edge"](u, v)], v))
    raise AssertionError("Missing bypass")


def infer(graph, weights, u):
    a, b = graph[u]
    A, B = weights[DESIGN["edge"](u, a)], weights[DESIGN["edge"](u, b)]
    S = A + B
    L = price(graph, weights, a, b, blocked=u)

    def observed(src, dst):
        # Arbitrary, different rest energies for the source and the sink.
        return 2 + 3 * src + 7 + 5 * dst + price(graph, weights, src, dst)

    contrast = observed(u, a) - observed(u, b) - observed(GATE, a) + observed(GATE, b)
    delta = contrast + price(graph, weights, GATE, a) - price(graph, weights, GATE, b)
    assert delta == max(-L, min(L, A - B))
    if abs(delta) < L:
        assert ((S + delta) / 2, (S - delta) / 2) == (A, B)
    return S, L, contrast, delta


def check():
    edges, _, _, _ = DESIGN["programme"]()
    equal = dict.fromkeys(edges, F(1))
    graph, programs = programmes()
    books = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    panels = DESIGN["calibration"]()
    assert set(books) == set(panels)
    result = {}
    for mode, raw in books.items():
        chart = DESIGN["JUNCTION"]["survey"](panels[mode])
        assert len(raw) == len(programs)
        for u, paths in programs.items():
            cases = raw[str(u)]
            assert len(cases) == len(paths)
            for path, pair in zip(paths, cases):
                assert len(pair) == 2
                for route, shot in zip((path, path[::-1]), pair):
                    TOMO["verify_route"](route, shot, chart, panels[mode]["priority"])
            scaled = infer(graph, equal, u)
            assert scaled[0] == 2 and scaled[1] == 6 and scaled[3] == 0
            result[u] = {
                "neighbours": graph[u],
                "travelPayments": [len(p) - 1 for p in paths],
                "correctedGroundDifference": int(scaled[3]),
            }
    checks = []
    for A, B in ((F(1), F(1)), (F(3, 4), F(5, 4)), (F(17), F(3)), (F(18), F(2))):
        weights = {**equal, (21, 32): A, (25, 32): B}
        values = infer(graph, weights, 32)
        checks.append([str(x) for x in values])
    assert checks[0][3] == "0" and checks[1][3] == "-1/2"
    assert checks[2] == checks[3] and checks[2][-1] == "6"
    paths = [p for pp in programs.values() for p in pp]
    return {
        "sites": result,
        "control32": [
            dict(zip(("sum", "bypass", "fourPairContrast", "correctedDifference"), c))
            for c in checks
        ],
        "routes": len(paths),
        "routedExposures": 4 * len(paths),
        "parkedExposures": 4 * len(paths),
        "paidTravelTickets": 4 * sum(len(p) - 1 for p in paths),
        "paidWithdrawals": 8 * len(paths),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions.")
    data = json.dumps(check(), indent=2, sort_keys=True) + "\n"
    path = HERE / "readings.json"
    if args.record:
        with path.open("x") as f:
            f.write(data)
    assert path.read_text() == data
    print(
        "Six source/sink-cancelled comparisons, matched detours and the saturation control checked."
    )
