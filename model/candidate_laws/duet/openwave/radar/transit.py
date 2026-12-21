"""Carried clock and crossing bill from conditional probabilities of further free motion."""

from functools import cache
from itertools import pairwise
from math import prod
import json
from pathlib import Path
import sys

from flint import acb_mat, arb, ctx
import numpy as np

from ... import candidate as law
from ...quantum.instrument import Branch, event
from ...receipts import same
from . import bounds, generate, memory, one_tick, spending

OUT = Path(__file__).with_suffix(".json")
GRAPH = generate.opening(0)
EDGE = {tuple(e): int(k) for e, k in zip(GRAPH.mesh.pair, GRAPH.mesh.port, strict=True)}
NEAR = {i: {k: int(sum(e) - i) for e, k in EDGE.items() if i in e} for i in range(20)}
FACES = [next(i for i, f in enumerate(GRAPH.face_homes) if h in f) for h in range(20)]
ROUTES = (
    (0, 1),
    (0, 4),
    (0, 6),
    (0, 1, 0),
    (0, 4, 0),
    (0, 6, 0),
    (0, 1, 2),
    (0, 6, 15),
)
# Chosen for span, before the billing test. a is nonaxial, b the other setting.
PREFIX = ("WWWW", "aRRR", "WWaa", "WWbb", "WWab", "WWWb", "WWWa", "WWba", "WWbR")
SUFFIX = ("WWWW", "RRRR", "aaWW", "bbWW", "abWW", "aWWW", "bWWW", "baWW", "RaWW")
AXIAL_P = ("WWWW", "abbb", "WWaa", "WWab", "WWWa", "Waab", "Wabb", "WWaR", "Waba")
AXIAL_S = ("WWWW", "bbba", "aaWW", "baWW", "aWWW", "baaW", "bbaW", "RaWW", "abaW")


def alphabet(h, avoid, reading):
    axes = sorted((k for k, j in NEAR[h].items() if j != avoid), key=lambda k: k == 1)
    assert len(axes) == 2 and axes[0] != 1
    first, second = (AXIAL_P, AXIAL_S) if axes[1] == 1 else (PREFIX, SUFFIX)
    return dict(zip("ab", axes, strict=True)), second if reading else first


def names(route):
    return alphabet(route[0], route[1], False), alphabet(route[-1], route[-2], True)


def port(h, j):
    return EDGE[tuple(sorted((h, j)))]


def geometry():
    _, _, turns, projectors = bounds.geometric()
    a = (-arb(1) / 16).exp()
    state = (projectors[0] + projectors[1] * a) * (1 / (1 + 2 * a))
    launch = acb_mat([[state[i // 3, i % 3]] for i in range(9)])
    trace = acb_mat([[int(i % 4 == 0) for i in range(9)]])
    pulses = {
        (axis, sign): bounds.channel(us[int(sign > 0)])
        for axis, us in turns.items()
        for sign in (-1, 1)
    }
    rates = {}
    for price in (7, 8, 9):
        ready, both = bounds.filters(projectors, price - 6)
        rates[price] = {"R": ready, "W": both - ready}
    return trace, launch, pulses, rates


def upper(halves):
    return (((3 + arb(5).sqrt()) / 2 - arb(halves) / 2) / 16).exp()


def tables(geo, route, sign):
    """Each table divides out the probability of its required addresses only."""
    trace, start, pulses, rates = geo
    (before, inputs), (after, outputs) = names(route)

    # Only the first crossing on a retrace needs the new single again.
    # Keep phase tag 4 there, summing work. The fresh upper mixture gives weight 1/2.
    def letters(price, axes):
        return rates[price] | {
            c: pulses[k, sign] * rates[price]["R"] * upper(9) for c, k in axes.items()
        }

    cols = [memory.after(word, start, letters(9, before)) for word in inputs]
    prep = acb_mat([[col[i, 0] for col in cols] for i in range(9)])
    prices = [9]
    moves = []
    for i, (h, j) in enumerate(pairwise(route)):
        refund = j == 0
        jump = (
            pulses[port(h, j), -sign]
            * rates[prices[-1]]["R"]
            * upper(8 if refund else 9)
        )
        if i == 0 and route[-1] == 0:
            jump *= arb("0.5")
        moves.append(jump)
        prices.append(prices[-1] + (1 if refund else -1))
    # The terminal comparison makes another paid move to a named virgin edge.
    final = trace * rates[prices[-1]]["R"] * upper(9)
    rows = []
    alphabet_end = letters(prices[-1], after)
    for word in outputs:
        row = final
        for c in reversed(word):
            row = row * alphabet_end[c]
        rows.append([row[0, i] for i in range(9)])
    read = acb_mat(rows)

    def response(inserts):
        data = prep
        for k, q in enumerate(prices):
            for mark in inserts.get(k, ""):
                data = rates[q][mark] * data
            if k < len(moves):
                data = moves[k] * data
        return read * data

    return response


def clock(inv, read):
    """Single-tick rate and phase reading using the two-block spectrum."""
    S, V = (read[c] * inv for c in "RW")
    a, b, p, q, cosine = one_tick.spectrum(S, V)
    assert 0 < p < q < 1
    angle = cosine.acos()
    I9 = acb_mat(np.eye(9, dtype=int).tolist())
    projector = (
        (V - I9 * (a * b))
        * (V - I9 * (b * b))
        * (1 / ((a * a - a * b) * (a * a - b * b)))
    )
    return p, q, angle, projector


def measured(response, key):
    # Expose only rounded joint frequencies divided by address probability.
    data = response(key)
    entries = [
        [memory.decimal(memory.value(data[i, j]), 70) for j in range(9)]
        for i in range(9)
    ]
    return acb_mat([[arb(x, "1e-70") for x in row] for row in entries])


@cache
def pending_count(homes):
    actors = generate.table()[1]
    return int(np.isin(actors, tuple(homes)).any(axis=1).sum())


def protocol(route, sign, inputs, outputs, inserts, terminal="move"):
    """Ordered watch list. Crossings are shared events of consecutive holders."""
    (before, _), (after, _) = names(route)
    steps = []

    def ask(h, word, axes):
        for c in word:
            if c in "RW":
                steps.append((h, law.Opportunity("face", FACES[h], 0), c))
            else:
                load(h, NEAR[h][axes[c]], "hold")

    def load(h, j, kind):
        move = int((h > j) != (sign < 0))
        steps.append(
            (
                h,
                event(GRAPH, sorted((h, j)), move if kind != "hold" else 1 - move),
                kind,
            )
        )

    ask(0, inputs, before)
    for i, h in enumerate(route):
        ask(h, inserts.get(i, ""), {})
        if i + 1 < len(route):
            load(h, route[i + 1], "tag" if i == 0 and route[-1] == 0 else "move")
    ask(h, outputs, after)
    peer = NEAR[h][after["a"]]
    assert peer not in route
    load(h, peer, terminal)
    return steps


def exposure(steps):
    factor = 1.0
    pending = frozenset()
    for _, op, _ in reversed(steps):
        pending = pending.union(GRAPH.actors(op))
        factor *= (25 if op.kind == "face" else 13) / pending_count(pending)
    return factor


def native(steps, sign, graph):
    """Read the full simulator at each comparison. Sum unused outputs analytically."""
    loads = np.ones(20, int)
    loads[0] += sign
    thermal = np.exp(-law.BETA * np.array([0, 1, 1]))
    tags = any(kind == "tag" for _, _, kind in steps)
    upper_levels = (3, 4) if tags else (4,)
    accepted = prior = 0.0
    for g, weight in enumerate(thermal / thermal.sum()):
        for t in upper_levels:
            sim = law.ExponentialRepair(loads, *graph)
            sim.reserve2.fill(9)
            sim.energy2 = sim.total()
            sim.hands[:] = np.eye(5)[t]
            sim.hands[0] = np.eye(5)[g]
            prob = weight / len(upper_levels)
            bills = []
            for h, op, kind in steps:
                assert sim.load[h] == 1 + sign
                if op.kind == "face":
                    where = sim.actors(op).index(h)
                    reply = [0] * 5
                    reply[where] = int(kind == "W")
                    rec, ans = sim.compare(op, Branch(reply))
                    assert rec["outcome"] in ("stable", "waiting")
                    prob *= ans[where]["probabilities"][reply[where]]
                    continue
                before = prob
                rec, ans = sim.compare(
                    op, Branch([0, 0, 0, 4] if kind == "tag" else [0, 0])
                )
                assert rec["outcome"] == "odd"
                assert (sim.load[h] == 1) == (kind != "hold")
                prob *= prod(a["probabilities"][0] for a in ans[:2])
                if kind == "tag":
                    assert ans[-1]["home"] == 0
                    prob *= ans[-1]["probabilities"][4]
                if kind != "hold":
                    bills.append(
                        (sum(rec["before"]["reserve2"]) - sum(rec["after"]["reserve2"]))
                        / 2
                    )
            prior += before
            accepted += prob
    return accepted, prior, bills


def short(route, sign, graph, clocks, survival):
    """Predict a subsequent approval without any of the long words in the tables."""
    p, q = clocks[0][:2]
    P, Q = clocks[1][:2]
    d = upper(9)
    answer = {}
    for mark, a, b in [("R", p, q), ("W", 1 - p, 1 - q)]:
        g = (survival * a + (1 - survival) * b) / (a + 2 * b)
        forecast = d * (Q + (P - Q) * g)
        joint = forecast * d * p * (a + 2 * b) / (1 + 2 * (-arb(1) / 16).exp())
        for terminal in ("move", "hold"):
            steps = protocol(route, sign, "", "", {0: mark}, terminal)
            observed, prior, bills = native(steps, sign, graph)
            assert bills == ([1, 1] if terminal == "move" else [1])
            assert abs(observed - float(joint)) < 1e-13
            assert abs(observed / prior - float(forecast)) < 1e-13
        answer[mark] = dict(
            next=float(forecast), joint=float(joint), raw=float(joint) * exposure(steps)
        )
    return answer


def results(geo, route, sign, graph, slope):
    response = tables(geo, route, sign)
    base = measured(response, {})
    assert abs(base.det()) > 0
    inv = base.inv()
    reads = [{c: measured(response, {i: c}) for c in "RW"} for i in range(len(route))]
    clocks = [clock(inv, r) for r in reads]
    for p, q, theta, proj in clocks:
        assert abs((q / p).log() / slope - 1) < 1e-11
        assert abs(theta - (q / p).log()) < arb("1e-18")
        assert abs(one_tick.trace(proj) - 1) < arb("1e-18")
    charges = []
    for i, (a, b) in enumerate(pairwise(reads)):
        ratio = memory.value(b["R"].det() / a["R"].det())
        charge = 2 * ratio.log() / (9 * slope)
        h = one_tick.trace(clocks[i][3] * clocks[i + 1][3]).sqrt()
        c = (ratio.log() / 9).exp()
        diff = max(
            abs(b["R"][x, y] / a["R"][x, y] - c) for x in range(9) for y in range(9)
        )
        if port(route[i], route[i + 1]) == 1:
            assert abs(h - 1) < arb("1e-18") and diff < arb("1e-18")
        else:
            assert abs(h - 1 + (2 - arb(3).sqrt()) * 6 / 25) < arb("1e-18")
            assert diff > arb("1e-5")
        charges.append(
            dict(
                cost=float(charge),
                survival=float(h),
                max_departure=round(float(diff), 14),
            )
        )
    both = {0: "R", len(route) - 1: "W"}
    cross = reads[-1]["W"] * inv * reads[0]["R"]
    direct = response(both)
    assert all(
        abs(cross[i, j] - direct[i, j]) < arb("1e-27")
        for i in range(9)
        for j in range(9)
    )
    # Different holds and face records on both sides of the crossing.
    (_, inputs), (_, outputs) = names(route)
    for x, y, key in [(0, 0, {}), (3, 5, {0: "W"}), (6, 7, {1: "R"}), (8, 8, both)]:
        steps = protocol(route, sign, inputs[y], outputs[x], key)
        prob, _, bills = native(steps, sign, graph)
        assert abs(prob - float(memory.value(response(key)[x, y]))) < 1e-11 * prob
        assert bills[-1] == 1
        assert all(
            abs(row["cost"] - bill) < 1e-11
            for row, bill in zip(charges, bills[:-1], strict=True)
        )
    return dict(
        route=list(route),
        sign=sign,
        clocks=[[float(v) for v in row[:3]] for row in clocks],
        crossings=charges,
        held_example_raw=f"{prob * exposure(steps):.10e}",
        short=short(route, sign, graph, clocks, h) if len(route) == 2 else None,
    )


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    slope = spending.verify()["calibration"]["per_unit"]
    graph = law.graph()
    with ctx.workprec(480):
        geo = geometry()
        cases = [results(geo, r, s, graph, slope) for s in (1, -1) for r in ROUTES]
    for rec in cases:
        if rec["short"] is None:
            continue
        axis = cases[0]["short"]
        values = rec["short"]
        assert abs(sum(values[k]["joint"] - axis[k]["joint"] for k in "RW")) < 1e-13
        if rec["route"][1] != 1:
            assert axis["R"]["next"] - values["R"]["next"] > 5e-5
            assert values["W"]["next"] - axis["W"]["next"] > 2e-4
    return dict(held=81 * len(cases), slope=slope, cases=cases)


def verify():
    report = collect()
    if not same(report, json.loads(OUT.read_text())):
        raise ValueError("Carried clock readings changed")
    return report


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        OUT.write_text(json.dumps(collect(), indent=2) + "\n")
    else:
        print(verify()["held"])
