"""Compare orders of paid tickets without synchronizing two observers' books."""

import argparse
from fractions import Fraction
from itertools import combinations
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
CUT = HERE.parents[1] / "cut_variance"
MATERIAL = CUT / "entropy_volume/material_probe"
sys.path.insert(0, str(MATERIAL))
from read_probe import MASKS, after_source, book, load, transfers  # noqa: E402


def circuits(state, emitter, recipient):
    """Breadth-first enumeration of every shortest simple return path."""
    paths = [[recipient]]
    while paths:
        next_paths, closed = [], []
        for path in paths:
            for home in state[path[-1]]["near"]:
                if home not in state or home in path:
                    continue
                if home == emitter:
                    if len(path) > 1:
                        closed.append([emitter, *path])
                else:
                    next_paths.append([*path, home])
        if closed:
            return sorted(closed)
        paths = next_paths
    return []


def cyclic_witness(trains, sign, column):
    """For each first ticket choose the earliest feasible next in the signed order."""
    ordered = trains if sign == 1 else [list(reversed(train)) for train in trains]
    for first in ordered[0]:
        picked = [first]
        for index, train in enumerate(ordered[1:], 1):
            k = column + 2 * (index % 2)
            following = next((row for row in train if sign * (row[k] - picked[-1][k]) > 0), None)
            if following is None:
                break
            picked.append(following)
        if len(picked) == len(ordered) and sign * (first[column] - picked[-1][column]) > 0:
            return [row[0] for row in picked]
    return None


def width_infimum(left, right):
    """Exact pairwise bound from the upper envelope of the affine constraints."""
    upper = [(a, b) for a in left for b in right if a[3] < b[3]]
    lower = [(a, b) for a in left for b in right if a[3] > b[3]]
    lines = {0: (0, None)}
    for a, b in upper:
        for c, d in lower:
            ds, dt = a[2] - c[2], d[2] - b[2]
            slope = ds - dt
            if slope not in lines or dt > lines[slope][0]:
                lines[slope] = (dt, [a[0], b[0], c[0], d[0]])
    # Lines below the top envelope cannot determine a width. Each retained
    # line begins where it passes the preceding line in order of slope.
    hull = []
    for slope, (offset, _) in sorted(lines.items()):
        start = None
        while hull:
            prev, prev_offset, prev_start = hull[-1]
            start = Fraction(prev_offset - offset, slope - prev)
            if prev_start is None or start > prev_start:
                break
            hull.pop()
        hull.append((slope, offset, start if hull else None))
    candidates = {Fraction(0), Fraction(1)}
    candidates.update(start for _, _, start in hull if start is not None and 0 < start < 1)
    width, lam = min((max(s * x + b for s, (b, _) in lines.items()), x) for x in candidates)
    active = [[s, b, rows] for s, (b, rows) in sorted(lines.items()) if rows and s * lam + b == width]
    return dict(infimum=str(width), lambdaAtMinimum=str(lam), supportingLines=active)


# An exact alternative at width one. Printed issue s allows time in
# rate*(s-1900+[0,1])+offset. Offsets include a constant door delay.
# These feasible coefficients were fitted to orders within each opening.
MODELS = {
    1500: {43: ("641/646", "-21385/646"), 45: ("1", "0"), 95: ("21/17", "-41421/646")},
    1501: {43: ("1", "-743/20"), 45: ("1", "0"), 95: ("47/40", "-629/10")},
}


def verify_order_model(trains, model):
    """Construct strictly ordered arrivals inside every interval with rational arithmetic."""
    windows = []
    for source, train in trains.items():
        rate, origin = map(Fraction, model[source])
        assert rate > 0
        for _, _, sent, received_entry, _ in train:
            low = rate * (sent - 1900) + origin
            windows.append((received_entry, low, low + rate))
    windows.sort()
    assert len({entry for entry, _, _ in windows}) == len(windows)
    margin = min(high - low for j, (_, _, high) in enumerate(windows) for _, low, _ in windows[:j + 1])
    assert margin > 0
    step = margin / (len(windows) + 1)
    current = None
    for _, low, high in windows:
        current = low if current is None else max(current + step, low)
        assert low <= current < high
    return str(margin)


def arm(seed, state, words, marked):
    pairs = {(45, h) for h in state[45]["near"]} | {(h, 66) for h in state[66]["near"]}
    rings = circuits(state, 45, 66)
    cycles = []
    for ring in rings:
        assert len(ring) % 2 == 0
        edges = []
        for i, home in enumerate(ring):
            other = ring[(i + 1) % len(ring)]
            edges.append((home, other) if i % 2 == 0 else (other, home))
        pairs.update(edges)
        cycles.append(edges)
    trains = {edge: transfers(words, state, *edge) for edge in sorted(pairs)}
    for train in trains.values():
        for a, b in zip(train, train[1:]):
            assert b[0] == a[0] + 1 and all(b[k] > a[k] for k in (1, 2, 3, 4))
    for control in marked:
        assert all(transfers(control, state, *edge) == rows for edge, rows in trains.items())
    tested = {}
    for ring, edges in zip(rings, cycles):
        ring_trains = [trains[edge] for edge in edges]
        assert all(ring_trains)
        tested["-".join(map(str, ring))] = {
            name: [cyclic_witness(ring_trains, sign, column) for sign in (1, -1)]
            for name, column in (("entryOrder", 1), ("strictClockOrder", 2))
        }
    incoming = {h: trains[h, 66] for h in sorted(state[66]["near"])}
    outgoing = {h: trains[45, h] for h in sorted(state[45]["near"])}
    return dict(
        paidIssuesAt45Ranks7to9={str(h): rows[6:9] for h, rows in outgoing.items()},
        paidTrainsReceivedAt66={str(h): rows for h, rows in incoming.items()},
        cycleWitnesses=tested,
        emitterWindowWidths={
            f"{a}-{b}": width_infimum(incoming[a], incoming[b]) for a, b in combinations(incoming, 2)
        },
        jointWidthOneMargin=verify_order_model(incoming, MODELS[seed]),
    )


def opening(seed):
    originals = load((CUT if seed == 1500 else CUT / "nested_sources") / f"books-202-{seed}.json.gz")
    sites = {int(h): row for h, row in originals["sites"].items()}
    probes = load(MATERIAL / f"paired-{seed}.json.gz")
    controls = load(MATERIAL / "tagged-paired.json.gz") if seed == 1500 else {}
    out = {}
    for mask in MASKS:
        k = str(mask)
        state = after_source(sites, book(originals["modes"]["location"]["runs"][k]["words"]))
        tagged = [book(mode[k]["words"]) for mode in controls.values()]
        out[k] = arm(seed, state, book(probes[k]["11+10"]), tagged)
    return dict(sharedOrderModel={str(h): pair for h, pair in MODELS[seed].items()}, arms=out)


def check_source_comparison(report):
    widths = {"1500": ["0"] * 5 + ["2/5", "0", "0"], "1501": ["0"] * 6 + ["2/11", "2/11"]}
    for seed, expected in widths.items():
        arms = report[seed]["arms"]
        assert [arm["emitterWindowWidths"]["43-95"]["infimum"] for arm in arms.values()] == expected
        for mask, arm in arms.items():
            assert all(w is None for cycle in arm["cycleWitnesses"].values() for pair in cycle.values() for w in pair)
            if seed == "1500":
                trains = arm["paidTrainsReceivedAt66"]
                arrivals = []
                for h, ticket, issue in (("43", 658, 1969), ("95", 662, 1981), ("45", 647, 1936)):
                    row, = [row for row in trains[h] if row[0] == ticket]
                    assert row[2] == issue
                    arrivals.append(row[4])
                assert arrivals == ([1967, 1966, 1965] if mask == "11" else [1965, 1966, 1967])
    assert report["1500"]["arms"]["11"]["emitterWindowWidths"]["43-95"]["lambdaAtMinimum"] == "7/15"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Verification uses assertions")
    report = {str(seed): opening(seed) for seed in (1500, 1501)}
    check_source_comparison(report)
    path = HERE / "crossed-clocks.json"
    encoded = json.dumps(report, separators=(",", ":")) + "\n"
    if args.record:
        path.write_text(encoded)
    else:
        assert path.read_text() == encoded
    for seed, data in report.items():
        print(seed, "43/95 width infima by placement:", [arm["emitterWindowWidths"]["43-95"]["infimum"] for arm in data["arms"].values()])
