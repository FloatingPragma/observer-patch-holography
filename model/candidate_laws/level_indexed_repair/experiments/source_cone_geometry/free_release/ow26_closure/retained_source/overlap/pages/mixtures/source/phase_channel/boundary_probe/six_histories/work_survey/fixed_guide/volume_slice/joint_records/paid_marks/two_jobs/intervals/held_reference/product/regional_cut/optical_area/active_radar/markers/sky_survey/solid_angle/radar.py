"""Witness a shared set of six ranges against independently recorded marker returns."""

from collections import Counter
from fractions import Fraction as Q
from graphlib import TopologicalSorter
from itertools import combinations, product
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
MARK = HERE.parents[1]
TICKET = run_path(str(MARK / "ranges/work_ruler/return_ticket/either_end/tickets.py"))
RADAR = run_path(str(MARK / "ranges/read.py"))
load = RADAR["load"]
EDGES = tuple(combinations(range(4), 2))
BOXES = {
    edge: (Q(lo, 1000), Q(hi, 1000))
    for edge, (lo, hi) in zip(
        EDGES,
        ((982, 986), (714, 719), (978, 984), (885, 891), (1075, 1082), (882, 885)),
        strict=True,
    )
}


def paths(panel, name, archive):
    vs = panel["vertices"]
    raw = panel["samples"][name]["zero"]
    graph = RADAR["history"](raw, panel["roster"])
    order = list(TopologicalSorter(graph).static_order())
    tickets, past = TICKET["matching_tickets"](graph), {}
    shots = [dict() for _ in vs]
    for mode, group in archive.items():
        positive = mode == "fresh"
        for key, row in group["samples"][name].items():
            a, b, gate, dwell = map(int, key.split("/"))
            assert all(
                bytes.fromhex(row["words"][h]).translate(OPS)
                == bytes.fromhex(w).translate(OPS)
                for h, w in raw.items()
            )
            first = RADAR["nodes"](row, vs[a], vs[b], positive)
            if None not in first:
                shots[a][mode, b, gate, dwell] = TICKET["return_ticket"](
                    row, first, positive, graph, tickets, past
                )
    return raw, graph, order, shots


OPS = bytes(x & ~24 for x in range(256))


def solve(graph, order, ticks, free, equations):
    import numpy as np
    from scipy.optimize import linprog

    lo, hi = RADAR["project"](graph, order, list(ticks))
    ancestors, position = RADAR["reach_selected"](graph, order, free)
    ix = {n: i for i, n in enumerate(free)}
    ub, rhs = [], []
    for n, i in ix.items():
        for p, j in ix.items():
            if p != n and (ancestors[n] >> position[p]) & 1:
                row = np.zeros(len(ix))
                row[j], row[i] = 1.0, -1.0
                ub.append(row)
                rhs.append(-0.0001)
    eq, out = [], []
    for nodes, val in equations:
        row = np.zeros(len(ix))
        for n, sign in zip(nodes, (-1, 1, -1, 1), strict=True):
            if n in ix:
                row[ix[n]] += sign
            else:
                val -= sign * ticks[n]
        eq.append(row)
        out.append(float(val))
    bounds = [
        (lo[n] + 0.0001 if lo[n] else None, hi[n] - 0.0001 if n in hi else None)
        for n in free
    ]
    ans = linprog(
        np.zeros(len(ix)),
        A_ub=ub or None,
        b_ub=rhs or None,
        A_eq=eq,
        b_eq=out,
        bounds=bounds,
        method="highs",
    )
    if not ans.success:
        raise ValueError(ans.message)
    return [Q(float(v)).limit_denominator(10**7) for v in ans.x]


def inequalities(graph, order, ticks, free, shots, caller):
    """A t <= c + b.r from the closure of strict order and both timing equalities."""
    lo, hi = RADAR["project"](graph, order, list(ticks))
    ancestors, position = RADAR["reach_selected"](graph, order, free)
    result = []
    for n in free:
        if lo[n]:
            result.append(({n: -1}, (-lo[n], 0, 0, 0, 0)))
        if n in hi:
            result.append(({n: 1}, (hi[n], 0, 0, 0, 0)))
        for prior in free:
            if prior != n and ancestors[n] & (1 << position[prior]):
                result.append(({prior: 1, n: -1}, (0, 0, 0, 0, 0)))
    for (_, b, _, _), ns in sorted(shots.items()):
        for direction in (-1, 1):
            co = Counter()
            rhs = [0] * 5
            rhs[b + 1] = Q(direction) / RADAR["SCALES"][caller]
            for event, weight in zip(
                ns, (-direction, direction, -direction, direction), strict=True
            ):
                if event in ticks:
                    rhs[0] -= weight * ticks[event]
                else:
                    co[event] += weight
            result.append((dict(co), tuple(rhs)))
    return result


def separate(rows, free, boxes, a):
    import numpy as np
    from scipy.optimize import linprog

    A = np.array([[float(co.get(n, 0)) for n in free] + [1.0] for co, rhs in rows])
    mid = [1.0] + [
        float(sum(boxes[tuple(sorted((a, b)))]) / 2) if a != b else 0.0
        for b in range(4)
    ]
    cost = [
        sum(float(x) * y for x, y in zip(rhs, mid, strict=True)) for co, rhs in rows
    ]
    sol = linprog(
        cost, A_eq=A.T, b_eq=[0] * len(free) + [1], bounds=(0, None), method="highs"
    )
    assert sol.success and sol.fun < 0
    return [
        [i, str(Q(float(x)).limit_denominator(10**6))]
        for i, x in enumerate(sol.x)
        if x > 1e-9
    ]


def verify_exclusion(rows, witness, boxes, a):
    left = Counter()
    right = [Q(0)] * 5
    for i, coefficient in witness:
        w = Q(coefficient)
        assert w > 0
        co, terms = rows[i]
        for n, k in co.items():
            left[n] += w * k
        for j, c in enumerate(terms):
            right[j] += w * c
    assert not any(left.values()) and not right[a + 1]
    upper = right[0] + sum(
        c * boxes[tuple(sorted((a, b)))][int(c > 0)]
        for b, c in enumerate(right[1:])
        if c
    )
    assert upper < 0
    return tuple(right)


def check(boxes, generate=False):
    panel = load(MARK.parents[1] / "held.json.gz")
    archives = {m: load(MARK / (m + ".json.gz")) for m in ("fresh", "notch")}
    path = HERE / "charts.json.gz"
    certs = {} if generate else load(path)
    total = Counter()
    two_credit = set()
    for name in panel["samples"]:
        raw, graph, order, paths_by_caller = paths(panel, name, archives)
        if generate:
            certs[name] = []
        for a, v in enumerate(panel["vertices"]):
            shots = paths_by_caller[a]
            total.update(k[0] for k in shots)
            page = bytes.fromhex(raw[str(v)])
            anchors = [(v, j) for j, x in enumerate(page, 1) if x % 8 >= 3]
            ticks = {n: Q(j) for j, n in enumerate(anchors, 1)}
            free = sorted({n for ns in shots.values() for n in ns} - ticks.keys())
            peers = [b for b in range(4) if a != b]
            if generate:
                certs[name].append([])
            if a in (1, 3):
                launch, land, reply, end = shots["fresh", 0, 2, 0]
                prior = max((n for n in ticks if n[1] < launch[1]), key=lambda n: n[1])
                assert ticks[prior] == 3 and launch[1] == 9
                assert (
                    land[0] == reply[0] == panel["vertices"][0] and land[1] < reply[1]
                )
                if ticks[end] - ticks[prior] == 2:
                    two_credit.add((name, a))
                rows = inequalities(graph, order, ticks, free, shots, a)
                if generate:
                    certs[name][a] = separate(rows, free, boxes, a)
                obstruction = verify_exclusion(rows, certs[name][a], boxes, a)
                if name == "00/11 EE":
                    scale = next(abs(x) for x in obstruction[1:] if x)
                    print(
                        "Necessary affine bound >= 0 at caller",
                        a,
                        tuple(x / scale for x in obstruction),
                    )
                continue
            for j, bits in enumerate(product(range(2), repeat=3)):
                lengths = {
                    b: boxes[tuple(sorted((a, b)))][bit]
                    for b, bit in zip(peers, bits, strict=True)
                }
                equations = [
                    (nodes, lengths[b] / RADAR["SCALES"][a])
                    for (_, b, _, _), nodes in shots.items()
                ]
                if generate:
                    try:
                        values = solve(graph, order, ticks, free, equations)
                    except ValueError as err:
                        raise ValueError((name, a, lengths)) from err
                    certs[name][a].append([str(x) for x in values])
                else:
                    values = list(map(Q, certs[name][a][j]))
                fixed = ticks | dict(zip(free, values, strict=True))
                for ns, val in equations:
                    start, land, reply, end = (fixed[n] for n in ns)
                    assert (
                        start < land < reply < end and land - start + end - reply == val
                    )
                RADAR["check_extension"](graph, order, fixed)
    assert total == {"fresh": 384, "notch": 184}
    both = {
        n for n in panel["samples"] if (n, 1) in two_credit and (n, 3) in two_credit
    }
    assert both == {"00/11 EE", "01/10 EE"} | {
        n for n in panel["samples"] if n.endswith("LL")
    }
    assert all((n, 1) in two_credit for n in panel["samples"])
    if generate:
        with path.open("xb") as f:
            f.write(
                gzip.compress(
                    json.dumps(certs, separators=(",", ":")).encode(), mtime=0
                )
            )
    print(
        "568 paired returns; 128 complete date charts at Z/M and 16 exact obstructions at L/R."
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record creates the proposal.")
    check(BOXES, bool(sys.argv[1:]))
    if not sys.argv[1:]:
        TICKET["check"]()
