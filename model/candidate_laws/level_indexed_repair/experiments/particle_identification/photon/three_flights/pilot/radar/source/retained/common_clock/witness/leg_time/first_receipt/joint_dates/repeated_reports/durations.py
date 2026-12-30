"""Exact compatible reciprocal transit times on the complete received-clock records."""

import argparse
from fractions import Fraction as Q
from pathlib import Path
import gzip
import json
from runpy import run_path

HERE = Path(__file__).resolve().parent
EDGE = {160, 417}


def templates(guide, data):
    ordinary = {row[0]: row[3] for row in guide["archive"]()}
    result = set()
    allcases = 0
    distinct = 0
    for key, rows in data.items():
        seen = set()
        receivers = set(ordinary[key])
        pilots = {}
        for u in receivers:
            (payer,) = set(guide["RELAY"]["P"]["peers"](u)) - receivers
            pilots[u] = payer
        for case, row in rows.items():
            normalized = tuple(
                sorted(
                    (h, bytes(x % 8 for x in bytes.fromhex(blob)))
                    for h, blob in row["raw"].items()
                )
            )
            allcases += 1
            if normalized in seen:
                continue
            distinct += 1
            seen.add(normalized)
            books, links = guide["RELAY"]["L"]["signed"](row["raw"], False)
            words = {
                u: [v if side == "out" else -v for side, v, _ in b]
                for u, b in books.items()
            }
            sequence, pred = guide["CLOCK"]["order"](words)
            pins = {}
            for u, p in pilots.items():
                stamps = [i for i, v in enumerate(words[u]) if v == -p]
                assert len(stamps) == 36
                for n, i in enumerate(stamps, 1):
                    pins[u, i] = ((key, u), n, 0)
            for receipt, sender in links.items():
                if {receipt[0], sender[0]} != EDGE:
                    continue
                assert receipt not in pins and sender not in pins
                origin = (key, case, *sender)
                pins[sender] = (origin, 0, 0)
                pins[receipt] = (origin, 0, 1)
            frontier = {}
            for event in sequence:
                preceding = set().union(*(frontier[e] for e in pred[event]))
                if event in pins:
                    target, c, d = pins[event]
                    for e in preceding:
                        source, a, b = pins[e]
                        result.add((source, target, a - c, b - d))
                    preceding = {event}
                frontier[event] = preceding
    return result, allcases, distinct


def feasible(inequalities, tau, strict):
    nodes = {u for u, v, a, b in inequalities} | {v for u, v, a, b in inequalities}
    # All bounds have denominator dividing tau.denominator. Any positive
    # cycle slack is at least 1 unit on that grid. This uniform epsilon
    # preserves it on every simple cycle, which has at most len(nodes) edges.
    margin = Q(1, tau.denominator * (len(nodes) + 1)) if strict else Q(0)
    weights = {}
    for u, v, a, b in inequalities:
        w = a + b * tau + margin
        weights[u, v] = max(w, weights.get((u, v), w))
    denom = tau.denominator * (len(nodes) + 1) if strict else tau.denominator
    arcs = [(u, v, int(w * denom)) for (u, v), w in weights.items()]
    origins = dict.fromkeys(nodes, 0)
    for _ in range(len(nodes)):
        moved = False
        for u, v, x in arcs:
            if origins[v] < origins[u] + x:
                origins[v] = origins[u] + x
                moved = True
        if not moved:
            break
    succeeds = all(origins[v] >= origins[u] + w for u, v, w in arcs)
    if succeeds:
        for u, v, a, b in inequalities:
            excess = Q(origins[v] - origins[u], denom) - a - b * tau
            assert excess > 0 if strict else excess >= 0
    return succeeds


def main(joint):
    g = run_path(str(joint / "guide.py"))
    data = json.loads(gzip.decompress((HERE / "early_rounds.json.gz").read_bytes()))
    constraints, total, unique = templates(g, data)
    assert (total, unique, len(constraints)) == (32, 16, 3238)
    for endpoint in (Q(0), Q(1, 2)):
        assert feasible(constraints, endpoint, False)
        assert not feasible(constraints, endpoint, True)
    for interior in (Q(1, 1000), Q(1, 4), Q(499, 1000)):
        assert feasible(constraints, interior, True)
    print(
        "The weak endpoint calendars and strict midpoint calendar interpolate every strictly positive reciprocal flight below 1/2. Both endpoints fail strict order."
    )
    print(
        total,
        "exposures,",
        unique,
        "distinct ordered histories,",
        len(constraints),
        "anchor inequalities.",
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions.")
    parser = argparse.ArgumentParser()
    parser.add_argument("joint_dates", type=Path, nargs="?", default=HERE.parent)
    main(parser.parse_args().joint_dates.resolve())
