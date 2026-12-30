"""Check optical calibrations and their bounds using only the measured local orders."""

from fractions import Fraction as F
from collections import defaultdict, deque
from pathlib import Path
from runpy import run_path
from math import lcm
import json

HERE = Path(__file__).resolve().parent
LIVE = HERE.parents[1]
W = run_path(str(LIVE.parent / "leg_times/witness/read.py"))
M = W["R"]["M"]
ZERO = (0, 0, 0, 0, 0)
ROOT = ("motor origin", 0)


# Affine weights are constant + P_Y, P_Z, d_XY and d_YZ terms; P_X defines one turn.
def term(i, value):
    return tuple(value if j == i else 0 for j in range(5))


def inputs():
    width = "14"
    old = M["load"](LIVE.parent / "leg_times/books.json.gz")[width]
    new = M["load"](LIVE.parent / "leg_times/witness/books.json.gz")[width]
    mounted = M["load"](LIVE / "motors/books.json.gz")[width]
    motion = M["load"](LIVE / "books.json.gz")[width]
    prior = old["trials"]["C3"]
    fresh = new["trials"]["C3"]
    h, case = next(iter(fresh["continuation"].items()))
    source = prior["continuation"][h]
    x, y, z = case["stations"]
    members = motion["trials"]["C3"]["continuation"][h]["stations"]
    qs = []
    meter = run_path(str(M["SOURCE"].parents[1] / "read.py"))
    for cut in mounted["prices"]["C3"][h].values():

        def purchased(who):
            book = cut["arms"][who]["book"]
            return {s: book.get(s, "") for s in cut["local"]}

        survey = dict(
            local=cut["local"],
            blank=purchased("zero"),
            columns={"96": {str(s): purchased(str(s)) for s in members}},
        )
        ds = meter["calibration"](survey, members, mounted["roster"])[96]
        qs.append((ds[x, y], ds[y, z], *(ds[members[0], v] for v in (x, y, z))))
    assert len(qs) == 2 and qs[0] == qs[1]
    edges = []

    def equal(a, b, weights):
        edges.extend(
            [(a, b, weights, False), (b, a, tuple(-v for v in weights), False)]
        )

    def add(run, mount, shot, chart, name, edge):
        order, marks, times = W["history"](run, mount, shot, chart, name)
        edges.extend((a, b, ZERO, True) for a, b, _, strict in order if strict)
        for key, j, k in marks:
            equal(("motor origin", j), key, term(j, k))
        if edge:
            tickets = W["R"]["PULSE"]["echo_tickets"](
                [{"words": shot["words"]}], chart, edge
            )
            assert len(tickets) == 2
            for tk in tickets:
                equal(*times[tk], term(3 if x in edge else 4, 1))
        return times

    for name, shot in source["shots"].items():
        assert W["R"]["cut_book"](shot, old["sources"], prior) == ([], True)
        edge = (
            tuple(case["stations"]["XYZ".index(ch)] for ch in name)
            if name in W["R"]["LABELS"]
            else None
        )
        times = add(prior, source, shot, old["roster"], name, edge)
        if name == "flight":
            first, receive = times[0, x, y, 1]
            onward, arrive = times[0, y, z, 1]
            flight = (first, receive, onward, arrive)
    for name, rec in case["observations"].items():
        shot = rec["shot"]
        assert W["R"]["cut_book"](shot, new["sources"], fresh) == ([], True)
        echo = (y, z) if name in ("one", "six") else None
        times = add(fresh, case, shot, new["roster"], "relay-" + name, echo)
        if name in ("one", "six"):
            assert times[0, y, z, 1] == flight[2:]
    for j in range(1, 5):
        edges.append((ROOT, ROOT, term(j, -1), True))
    # Sort for portable indexing of independently checked bound certificates.
    return sorted(edges, key=repr), flight, qs[0]


def band(edges, qlo, qhi):
    # d_YZ lies between the two rational optical ratios times d_XY.
    return [
        *edges,
        (ROOT, ROOT, (0, 0, 0, qlo, -1), False),
        (ROOT, ROOT, (0, 0, 0, -qhi, 1), False),
    ]


def clock_order_only(edges):
    return [row for row in edges if row[0] == row[1] or not any(row[2][3:])]


def bracket_motor_marks(edges):
    graph = defaultdict(set)
    for a, b, w, strict in edges:
        if strict and not any(w):
            graph[a].add(b)
        if a in (ROOT, ("motor origin", 1)) and not strict:
            station = a[1]
            k = w[station]
            if k > 0:
                mark = ("mark", station, k)
                graph[mark].add(b)
                graph[b].add(mark)

    def precedes(start, stop):
        queue = deque([start])
        seen = {start}
        while queue:
            a = queue.popleft()
            if a == stop:
                return True
            for b in graph[a] - seen:
                queue.append(b)
                seen.add(b)
        return False

    for j, k, m, n in ((0, 3, 1, 3), (1, 3, 0, 4), (0, 5, 1, 5), (1, 5, 0, 6)):
        assert precedes(("mark", j, k), ("mark", m, n))
    return precedes


def limiting_system(edges, q, travel):
    closed = [(a, b, w, False) for a, b, w, _ in band(edges, q, q)]
    for sign in (-1, 1):
        closed.append((ROOT, ROOT, (sign * travel, 0, 0, -sign, 0), False))
    return closed


def fixed_ratio(edges, flight, k):
    _, y, _, z = flight
    return [*edges, (y, z, term(3, k), False), (z, y, term(3, -k), False)]


def verify_dates(edges, parameters):
    values = (1, *map(F, parameters))
    weights = [
        sum(r * v for r, v in zip(row, values, strict=True)) for _, _, row, _ in edges
    ]
    unit = lcm(*(v.denominator for v in weights))
    nodes = {n for a, b, *_ in edges for n in (a, b)}
    base = len(nodes) + 1
    graph = defaultdict(list)
    for (a, b, _, strict), v in zip(edges, weights, strict=True):
        graph[a].append((b, int(v * unit) * base + strict))
    queue = deque(nodes)
    pending = set(nodes)
    stamp = dict.fromkeys(nodes, 0)
    depth = dict.fromkeys(nodes, 0)
    while queue:
        a = queue.popleft()
        pending.remove(a)
        for b, w in graph[a]:
            if stamp[b] < stamp[a] + w:
                stamp[b] = stamp[a] + w
                depth[b] = depth[a] + 1
                assert depth[b] < base, "Positive timing cycle"
                if b not in pending:
                    queue.append(b)
                    pending.add(b)
    dates = {n: F(v - stamp[ROOT], unit * base) for n, v in stamp.items()}
    for (a, b, _, strict), w in zip(edges, weights, strict=True):
        delta = dates[b] - dates[a]
        assert delta > w if strict else delta >= w
    return dates


def check_bound(edges, dual, axis, sign):
    net = defaultdict(F)
    result = [F(0)] * 5
    for index, multiple in dual:
        a, b, w, _ = edges[index]
        v = F(multiple)
        assert v > 0
        net[a] -= v
        net[b] += v
        for j, t in enumerate(w):
            result[j] += t * v
    assert not any(net.values()) and tuple(result[1:]) == term(axis, sign)[1:]
    # Summing all these observer inequalities gives 0 >= constant + sign*parameter.
    return -result[0] / sign


def main():
    evidence = json.loads((HERE / "calibration.json").read_text())
    edges, flight, (xx, yy, rx, ry, rz) = inputs()
    lo, hi = map(F, evidence["ratio_enclosure"])
    assert 0 < lo and lo**2 < yy / xx < hi**2
    bracket_motor_marks(edges)
    broader = band(edges, lo, hi)
    for label, system in (("order", clock_order_only(edges)), ("reciprocal", edges)):
        for key, item in evidence[label].items():
            axis, sign = map(int, key.split("/"))
            assert check_bound(system, item["dual"], axis, sign) == F(item["value"])
            assert any(system[i][-1] for i, _ in item["dual"])
    for key, item in evidence["bounds"].items():
        axis, sign = map(int, key.split("/"))
        bound = check_bound(broader, item["dual"], axis, sign)
        assert bound == F(item["value"]) and any(
            broader[i][-1] for i, _ in item["dual"]
        )
        print(
            ("P_Y", "P_Z", "XY travel", "YZ travel")[axis - 1],
            "<" if sign > 0 else ">",
            bound,
        )
    for ratio in (F(5, 4), F(2)):
        systems = fixed_ratio(edges, flight, ratio)
        for node, stamp in (
            (("motor origin", 1), F(11, 64)),
            (("motor origin", 2), -F(59, 64)),
            (flight[0], F(97, 32)),
        ):
            systems.extend(
                [
                    (ROOT, node, term(0, stamp), False),
                    (node, ROOT, term(0, -stamp), False),
                ]
            )
        for q in (lo, hi):
            p = (1, 1, F(1, 8), q / 8)
            dates = verify_dates(systems, p)
            x, y, out, z = (dates[v] for v in flight)
            assert (x, y) == (F(97, 32), F(101, 32))
            assert y - x == p[2] and z - out == p[3] and (z - y) / (y - x) == ratio
        print(
            "Same periods, origins, first transit and optical speed allow positional duration ratio",
            ratio,
        )
    assert F(evidence["bounds"]["3/1"]["value"]) == F(1, 2)
    for travel in (F(0), F(1, 2)):
        for q, p in zip((lo, hi), evidence["limits"][str(travel)], strict=True):
            verify_dates(limiting_system(edges, q, travel), list(map(F, p)))
    # Convex interpolation at fixed travel establishes the limiting assignments
    # at the exact irrational ratio. Mixing with a strict interior solution
    # gives every transit strictly between the two limits at that same ratio.
    print("Exact attainable XY transit interval: (0, 1/2) of one X motor turn.")
    threshold = run_path(str(LIVE / "read.py"))["thresholds"]((rx, ry, rz))
    assert F(5, 4) < threshold[0] <= threshold[1] < 2


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
