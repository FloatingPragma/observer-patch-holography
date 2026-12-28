"""Check every two-ended travel book and the exact inversion of the link-price experiment."""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction as F
import gzip
from heapq import heappop, heappush
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
DESIGN = runpy.run_path(str(HERE / "design.py"))
JUNCTION = DESIGN["JUNCTION"]


def inverse(rows):
    n = len(rows)
    aug = [[*map(F, row), *[F(i == j) for j in range(n)]] for i, row in enumerate(rows)]
    for i in range(n):
        j = next(j for j in range(i,n) if aug[j][i])
        aug[i], aug[j] = aug[j], aug[i]
        p = aug[i][i]
        aug[i] = [x/p for x in aug[i]]
        for j in range(n):
            if i != j and (p := aug[j][i]):
                aug[j] = [x-p*y for x,y in zip(aug[j],aug[i])]
    for i, row in enumerate(aug):
        assert row[:n] == [int(i==j) for j in range(n)]
    return [row[n:] for row in aug]


def price_to_gate(links, prices):
    graph = defaultdict(list)
    for (u,v), w in zip(links,prices):
        graph[u].append((v,w))
        graph[v].append((u,w))
    heap, settled = [(F(0),32)], set()
    while heap:
        cost, u = heappop(heap)
        if u == 5:
            return cost
        if u not in settled:
            settled.add(u)
            for v, w in graph[u]:
                if v not in settled:
                    heappush(heap, (cost+w,v))
    raise AssertionError("Unreachable gate")


def verify_route(route, arms, chart, priority):
    trace = defaultdict(bytearray)
    for u,v in zip(route, route[1:]):
        trace[u].append(chart[u].index(v))
        trace[v].append(3+priority[v].index(u))
    assert arms["sent"]["travel"] == {str(k):v.hex() for k,v in trace.items()}
    assert not arms["held"]["travel"]
    for arm in arms.values():
        paid = JUNCTION["transfers"](arm["withdrawal"], chart, priority)
        assert paid.total() == 1
        ((payer,payee),) = paid
        assert payer == route[-1] and payee in chart[payer]
    assert arms["sent"]["withdrawal"] == arms["held"]["withdrawal"]


def check():
    links, loops, split, rows = DESIGN["programme"]()
    opened = [(u,v) for u,neighbours in split.items() for v in neighbours]
    routes = [*loops, *opened]
    raw = json.loads(gzip.decompress((HERE/"books.json.gz").read_bytes()))
    panels = DESIGN["calibration"]()
    for mode, books in raw.items():
        chart = JUNCTION["survey"](panels[mode])
        assert len(books) == len(routes)
        for route, directions in zip(routes, books):
            assert len(directions) == 2
            for path, arms in zip((route,route[::-1]), directions):
                verify_route(path, arms, chart, panels[mode]["priority"])
    assert set(raw) == {"ordinary","reversed"}

    # Every closed unsourced current uses both half-edges at a two-neighbour
    # site or neither. These six disjoint null vectors are independent.
    for u, (a,b) in split.items():
        i, j = links.index(DESIGN["edge"](u,a)), links.index(DESIGN["edge"](u,b))
        assert all(row[i] == row[j] for row in rows[:len(loops)])
    inv = inverse(rows)
    bound_loop = [sum(abs(v) for v in row[:len(loops)]) for row in inv]
    bound_split = [sum(abs(v) for v in row[len(loops):]) for row in inv]
    joint_bound = max(loop + 2*split for loop,split in zip(bound_loop,bound_split))

    # A full closed-current calibration cannot distinguish these two prices.
    equal = [F(1) for _ in links]
    shifted = equal.copy()
    shifted[links.index((21,32))] -= F(1,4)
    shifted[links.index((25,32))] += F(1,4)
    changes = [sum(v*(y-x) for v,x,y in zip(row,equal,shifted)) for row in rows]
    assert changes == [F(0)]*len(loops) + [F(-1,2)] + [F(0)]*5
    assert [price_to_gate(links,v) for v in (equal,shifted)] == [3,F(13,4)]
    assert all(sum(c*d for c,d in zip(row,changes)) == y-x
               for row,x,y in zip(inv,equal,shifted))

    return {"workingLinks":len(links), "circuitLengths":dict(sorted(Counter(len(r)-1 for r in loops).items())),
            "closedRank":len(loops), "nullity":len(split), "fullRank":len(rows),
            "oneLinkPaths":len(opened), "splitSites":split,
            "travelStrokes":len(routes)*4, "heldControls":len(routes)*4,
            "paidTravelTickets":sum(len(r)-1 for r in routes)*4,
            "paidWithdrawals":len(routes)*8,
            "largestLoopErrorFactor":str(max(bound_loop)), "largestDifferenceErrorFactor":str(max(bound_split)),
            "perRawPriceErrorFactor":str(joint_bound), "heldRange32to5":["3","13/4"]}


def card(result):
    return {"label":"Which links can closed circuits price?",
            "observer":"The 38 working observers and the six two-neighbour stations",
            "clock":"Each relay records its incoming credit and its outgoing payment. Every terminal buys one more paid task.",
            "substrate":"Fund one unit for each of 48 circuits and 12 one-link paths. Reverse each route and compare with the grant parked at its terminal.",
            "reading":"Every closed circuit prices the two links at 32 together. Six local differences identify all 54 link prices under an additive energy law. Every routed and parked trial buys the same one task, leaving the physical energy readings open.",
            "values":[{"label":"Independent circuit readings","value":str(result["closedRank"])},
                      {"label":"Rank with six differences","value":str(result["fullRank"])},
                      {"label":"Routed / parked trials","value":f'{result["travelStrokes"]} / {result["heldControls"]}'}],
            "evidence":"tomography/README.md"}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions.")
    result = check()
    for filename, value in (("readings.json",result), ("card.json",card(result))):
        data = json.dumps(value,indent=2,sort_keys=True) + "\n"
        path = HERE/filename
        if args.record:
            with path.open("x") as f:
                f.write(data)
        assert path.read_text() == data
    print(f'{result["closedRank"]} circuit rows, six invisible edge differences, rank {result["fullRank"]} with open readings. Worst-case error multiplier {result["perRawPriceErrorFactor"]}.')
