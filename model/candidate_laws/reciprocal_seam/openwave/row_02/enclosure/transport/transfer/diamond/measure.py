"""Ask whether a regional logarithmic comparison can weigh one lower."""

import argparse
from collections import defaultdict
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
import json
from math import log
from pathlib import Path
import sympy as sp
from .. import measure as ring
from ..weights import measure as sharp

OUT = Path(__file__).with_name("readings.json")
TRIALS = [(0, "024"), (0, "135")] + [(j, s) for j in (2, 3, 4) for s in ("012", "024")]


def schedule(chart):
    rows = [
        (r, a, b, None) for r, (a, b) in zip(chart["ranks"], sharp.EDGES, strict=True)
    ]
    rows.extend((r, i, None, v) for i, _, r, v in chart["exterior"] if r)
    return sorted(rows, key=lambda x: x[0])


def reference(word, seat, order, back):
    """Include the other coherent order on this spoke whenever possible."""
    origins = sharp.preimages(word, order, back, False)
    assert origins.pop(word) == 1
    leaf = seat + 6
    if word[leaf] == 1:
        assert not origins
        return dict(orders=[], block=[["1"]], score=0.0, dephased=0.0)
    flipped = list(word)
    flipped[seat], flipped[leaf] = 4, 5
    flipped = tuple(flipped)
    alt = sharp.preimages(flipped, order, back, False)
    assert alt.pop(flipped) == 1 and origins == alt
    matrix = sp.eye(2)
    orientations = []
    for start, probability in origins.items():
        left, right = start[seat], start[leaf]
        assert {left, right} == {0, 6} and probability == F(1, 2)
        assert all(v == word[i] for i, v in enumerate(start) if i not in (seat, leaf))
        orientations.append([left, right])
        # A spoke is a bridge here. Both incoming orders give the same
        # outgoing gradients after dressing by the actual shift.
        modes = defaultdict(lambda: sp.zeros(2, 1))
        for t in sharp.repair_terms(left, right):
            idx = [(5, 4), (4, 5)].index((t.left, t.right))
            assert t.flux + (3 if right == 6 else 0) == 3 * idx
            modes[t.collar][idx] += t.amplitude
        for v in modes.values():
            matrix += v * v.T
    k = len(origins)
    assert matrix == sp.eye(2) + sp.Rational(k, 2) * sp.Matrix([[1, -1], [-1, 1]])
    return dict(
        orders=sorted(orientations),
        block=[[str(x) for x in row] for row in matrix.tolist()],
        even_odd=[str(F(1, 2 + k)), str(F(1 + k, 2 + k))],
        score=-log(1 + k) / 2,
        dephased=-log(1 + k / 2),
    )


def changes(j, suppliers):
    before, after = (ring.stationary(i, suppliers) for i in (j, (j + 2) % 6))
    diff = [y * y - x * x for x, y in zip(before, after, strict=True)]
    assert not any(diff[6:])
    return before, after, diff[:6]


def probe(j, key, order, back):
    suppliers = sorted((j + int(i)) % 6 for i in key)
    before, after, delta = changes(j, suppliers)
    assert not sum(delta) and all(d.denominator == 1 for d in delta)
    stock = [5] + [0] * 5 + [1 if (j + i) % 6 in suppliers else 4 for i in range(6)]
    initial = tuple(before[6 * r + (j + i) % 6] for r in range(2) for i in range(6))
    final = tuple(after[6 * r + (j + i) % 6] for r in range(2) for i in range(6))
    _, ops, e, b, _ = ring.transfer(stock, initial, ring.PROGRAMS["return"])
    assert e == final and b == 0
    rates = ring.compare(initial, ops, 1)
    assert all(F(r["phase"]) == 0 and r["visibility"] == 1 for r in rates.values())
    ends = []
    for pos in (j, (j + 2) % 6):
        word = tuple(
            [5 if i == pos else 0 for i in range(6)]
            + [1 if i in suppliers else 4 for i in range(6)]
        )
        ends.append(reference(word, pos, order, back))
    scores = {s: ends[1][s] - ends[0][s] for s in ("score", "dephased")}
    return dict(
        sender=j,
        receiver=(j + 2) % 6,
        leaves=suppliers,
        first=list(map(str, before)),
        last=list(map(str, after)),
        squares=list(map(int, delta)),
        ordinary_phase=rates["0"],
        endpoints=ends,
        change=scores,
    )


def residual(values):
    def x(j):
        return values[f"{j}/012"] - values[f"{j}/024"]

    return values["0/135"] - values["0/024"] - x(2) - 2 * x(3) - x(4)


def control(rows, mass, orientation=1):
    # A supplied unit hexagon, centre (±1,0), radius 4, modular gain 1.
    # The constant terms in each weight cancel separately.
    seat = [F(x * orientation, 8) for x in (2, 1, -1, -2, -1, 1)]
    mid = [(seat[i] + seat[(i + 1) % 6]) / 2 for i in range(6)]
    vals = {}
    for key, row in rows.items():
        dw = seat[row["receiver"]] - seat[row["sender"]]
        vals[key] = (
            mass * dw
            + sum(w * d for w, d in zip(mid, row["squares"], strict=True)) / 36
        )
    gain = seat[2] - seat[0]
    recovered = vals["0/024"] / gain - F(1, 24)
    assert residual(vals) == 0 and recovered == mass
    assert vals["0/135"] == gain * (recovered + F(1, 12))
    return dict(
        gain=str(gain),
        changes={k: str(v) for k, v in vals.items()},
        recovered=str(recovered),
    )


def run(collider=None):
    raw = sharp.OUTPUT.read_bytes()
    receipt = json.loads(raw)
    assert receipt["manifest_sha256"] == sharp.native.MANIFEST
    assert receipt["sites"] == ring.t.SITES
    if collider:
        assert sharp.source(collider) == receipt["chart"]
        ring.t.archive(collider)
    assert sharp.prior() == [F(1, 7)] * 7
    order = schedule(receipt["chart"])
    back = sharp.columns(collider)
    equal = [
        "".join(map(str, s))
        for s in combinations(range(6), 3)
        if sum(changes(0, s)[2]) == 0
    ]
    assert equal == ["012", "024", "135", "345"]
    rows = {f"{j}/{s}": probe(j, s, order, back) for j, s in TRIALS}
    for i in range(6):
        assert residual({k: r["squares"][i] for k, r in rows.items()}) == 0
    errors = {
        s: residual({k: r["change"][s] for k, r in rows.items()})
        for s in ("score", "dephased")
    }
    return dict(
        schema="ow02.ring.moments.v1",
        manifest_sha256=sharp.native.MANIFEST,
        reference_sha256=sha256(raw).hexdigest(),
        sites=receipt["sites"],
        equal_work_triplets=equal,
        comparisons=rows,
        residual_nats=errors,
        planted=[control(rows, m, v) for m in (F(0), F(1, 12)) for v in (1, -1)],
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("collider", type=Path)
    p.add_argument("--verify", action="store_true")
    args = p.parse_args()
    result = run(args.collider)
    if args.verify:
        if json.loads(OUT.read_bytes()) != result:
            raise ValueError("Transfer or reference changed")
        print("Verified eight equal-work transfers and four regional controls.")
    else:
        print(json.dumps(result, indent=2))
