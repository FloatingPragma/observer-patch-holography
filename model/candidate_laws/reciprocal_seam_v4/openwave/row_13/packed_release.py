"""Propose packed-release duals, or replay the deposited integers without solving."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import vstack

from . import span_window as span
from . import verify_packed_release as audit

OUT = Path(__file__).with_suffix(".json")
SCALE = 2**40
CASES = (([9], 195), ([3, 5, 9], 7770))
FREE = [0, 1, 3, 5, 7, 9, 11]
INITIAL = [i for i, holes in enumerate(span.MASKS)
           if any(holes.isdisjoint(range(k, k + 9)) for k in range(4))]


def guide():
    tail = span.source
    chart = tail.m.route(12, False)
    chart["companion"] = tail.m.route(13, False)["holders"][0]
    chart["manifest"] = tail.f.cuts.s.wiring(False)["manifest"]
    for path in (tail.OUT, span.OUT):
        old = json.loads(path.read_bytes())
        if any(old[key] != value for key, value in chart.items()):
            raise ValueError(f"guide differs from {path.name}")
    return chart


def system(layers, stops, support):
    # span.system starts at min(stops). Charge only real appointments.
    cost, eq, ine = span.system(layers, sorted({0, *stops}), 11)
    if 0 not in stops:
        cost[0] = 0
    rhs = [0] * (eq.shape[0] - 1) + [1]
    forbidden = np.zeros(cost.size, dtype=int)
    forbidden[:span.N] = 1
    forbidden[INITIAL] = 0
    bounds = [(0, None)] * cost.size
    if support == "row":
        eq = vstack([eq, forbidden[None, :]], format="csr")
        rhs.append(0)
    elif support == "bounds":
        for i in np.flatnonzero(forbidden):
            bounds[i] = (0, 0)
    elif support != "free":
        raise ValueError("unknown support")
    return cost, eq, ine, rhs, bounds


def numerator(system_data, y, w):
    cost, eq, ine, rhs, bounds = system_data
    defect = [SCALE * int(c) for c in cost.flat]
    for matrix, weights in ((eq, y), (ine, w)):
        for row, col, coefficient in zip(*_entries(matrix), strict=True):
            defect[col] -= int(coefficient) * weights[row]
    lower = sum(a * b for a, b in zip(rhs, y, strict=True))
    for start in range(0, len(defect), span.N):
        lower += min(defect[j] for j in range(start, start + span.N)
                     if bounds[j][1] != 0)
    return lower


def _entries(matrix):
    entries = matrix.tocoo()
    return entries.row, entries.col, entries.data


def solve(layers, stops, support, floor):
    data = system(layers, stops, support)
    cost, eq, ine, rhs, bounds = data
    result = linprog(cost.ravel(), ine, np.zeros(ine.shape[0]), eq, rhs,
                     bounds=bounds, method="highs-ds")
    if not result.success:
        raise RuntimeError(result.message)
    y, w = ([round(float(x) * SCALE) for x in group.marginals]
            for group in (result.eqlin, result.ineqlin))
    if max(w) > 0 or max(map(abs, y + w)) >= 2**46:
        raise ValueError("unusable dual proposal")
    lower = numerator(data, y, w)
    denominator = SCALE * len(stops)
    print(support, stops, Fraction(lower, denominator))
    if floor is not None and 10**6 * lower <= floor * denominator:
        raise ValueError("inconclusive integer proposal")

    def sparse(weights):
        return [[i, x] for i, x in enumerate(weights) if x]

    return dict(stops=stops, floor_per_million=floor, numerator=lower,
                denominator=denominator, y=sparse(y), w=sparse(w))


def propose(directory):
    chart = guide()
    layers = chart["layers"]
    solve(layers, FREE, "free", 2290)
    cases = [solve(layers, stops, "bounds", floor) for stops, floor in CASES]
    solve(layers, [9], "free", None)
    for stops, floor in CASES:
        solve(layers, stops, "row", floor)
    receipt = dict(guide=chart, scale=SCALE, initial=INITIAL, objective="occupied 0 AND 11",
                   sha256={name: sha256((OUT.parent / name).read_bytes()).hexdigest()
                           for name in audit.PINS}, cases=cases)
    audit.verify(receipt)
    directory.mkdir(parents=True, exist_ok=True)
    with (directory / OUT.name).open("x", encoding="utf-8") as file:
        json.dump(receipt, file, separators=(",", ":"))
        file.write("\n")


def check():
    receipt = audit.read(OUT)
    audit.verify(receipt)
    if receipt["guide"] != guide() or receipt["initial"] != INITIAL:
        raise ValueError("release differs")
    for case, (stops, _) in zip(receipt["cases"], CASES, strict=True):
        data = system(receipt["guide"]["layers"], stops, "bounds")
        y = audit.expand(case["y"], data[1].shape[0])
        w = audit.expand(case["w"], data[2].shape[0], negative=True)
        if numerator(data, y, w) != case["numerator"]:
            raise ValueError("vacancy replay differs")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--solve", type=Path, metavar="DIRECTORY")
    mode.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if args.check:
        check()
    else:
        propose(args.solve)
