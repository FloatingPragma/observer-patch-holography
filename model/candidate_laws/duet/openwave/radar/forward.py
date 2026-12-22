"""Pool every fresh two-leg route, then test both choices at a third contact."""

from copy import deepcopy
import json
from math import acos, cos, fsum, log, pi, prod, sin, sqrt

import numpy as np

from ... import candidate as law
from ...quantum.instrument import event
from . import bill, generate, power, relative


class NoPhase(law.ExponentialRepair):
    """Control changing only the phase of the successful clock filter."""

    def readiness_amplitudes(self, levels):
        p, (_, wait) = super().readiness_amplitudes(levels)
        return p, (np.sqrt(p), wait)


class ReversedPhase(law.ExponentialRepair):
    def readiness_amplitudes(self, levels):
        p, (ready, wait) = super().readiness_amplitudes(levels)
        return p, (ready.conj(), wait)


def near(x, y):
    assert abs(x - y) <= 3e-12 * max(abs(x), abs(y)), (x, y)


def launch(graph, t, upper, writer, instrument):
    if writer:
        # Both writers and their cancelling partners reverse with the probe.
        sim = bill.sources(graph, (t, writer * t), t)
        home = 11
    else:
        home = 0
        loads = np.ones(20, int)
        loads[home] += t
        sim = instrument(loads, *graph)
        sim.hands[:] = np.eye(5)[4]
    sim.hands[home] = np.eye(5)[4 if upper else 0]
    sim.check()
    return sim, home


def adjacency(graph):
    ports = [{} for _ in range(20)]
    for (a, b), port in zip(graph[0].pair.tolist(), graph[0].port.tolist(), strict=True):
        ports[a][b] = ports[b][a] = port
    # Check the address counts and port triples for every possible origin.
    for o, row in enumerate(ports):
        assert sorted(row.values()) == [0, 1, 5]
        for j in row:
            assert relative.address(o, j) == 13 / 250
            for k in ports[j].keys() - {o}:
                assert relative.address(o, j, k) == 13 / 335
                for h in ports[k].keys() - {j}:
                    assert h != o and relative.address(o, j, k, h) == 13 / 420
    return ports


def contact(sim, h, j, move=True, check=False):
    """Joint approval on the named setting, summing the departed single's tags."""
    if check:
        before = deepcopy(sim)
    rec, ans = bill.contact(sim, h, j, move)
    op = event(sim, sorted((h, j)), rec["choice"])
    assert generate.table()[0].count(op) == 13
    prob = float(prod(a["probabilities"][0] for a in ans[:2]))
    if check:
        total = 0
        for key, _, p, after in power.replies(before, op):
            if key[:2] == (0, 0):
                near(abs(np.vdot(after.hands[j], sim.hands[j])), 1)
                total += p
        near(total, prob)
    return prob


def path(start, route, ports, check):
    o, j, k = route
    sim = deepcopy(start)
    first = contact(sim, o, j, check=check)
    second = contact(sim, j, k, check=check)
    answer = float(bill.observed(deepcopy(sim), k))
    prefix = relative.address(o, j, k) * relative.address(j, k) * first * second
    move = hold = 0.0
    for h in sorted(ports[k].keys() - {j}):
        # Require h untouched from launch, even before the first move.
        mass = first * second * relative.address(o, j, k, h)
        mass *= relative.address(j, k, h) * relative.address(k, h)
        both = answer * float(bill.observed(deepcopy(sim), h))
        rates = [contact(deepcopy(sim), k, h, x) for x in (True, False)]
        near(rates[0], both)
        near(rates[1], both)
        move += mass * rates[0]
        hold += mass * rates[1]
    return dict(
        route=route,
        ports=[ports[o][j], ports[j][k]],
        admission=prefix,
        ready=answer,
        move=move,
        hold=hold,
    )


def panel(graph, ports, *, upper=False, writer=0, instrument=law.ExponentialRepair):
    result = {}
    for t, label in ((1, "double"), (-1, "vacancy")):
        start, o = launch(graph, t, upper, writer, instrument)
        audit = not writer and not upper and instrument is law.ExponentialRepair
        paths = [
            path(start, [o, j, k], ports, audit)
            for j in sorted(ports[o])
            for k in sorted(ports[j].keys() - {o})
        ]
        assert len(paths) == 6 and len({tuple(z["ports"]) for z in paths}) == 6
        total = fsum(row["admission"] for row in paths)
        result[label] = dict(
            admission=total,
            ready=fsum(row["admission"] * row["ready"] for row in paths) / total,
            move=fsum(row["move"] for row in paths),
            hold=fsum(row["hold"] for row in paths),
            paths=paths,
        )
    for a, b in zip(result["double"]["paths"], result["vacancy"]["paths"], strict=True):
        near(a["admission"], b["admission"])
        if upper or 1 in a["ports"]:
            near(a["ready"], b["ready"])
    return result


def calibration(graph):
    """Separate sharp first replies and one approved move on the oblique port."""
    sim, _ = launch(graph, 1, False, 0, law.ExponentialRepair)

    def sharp(halves, level):
        copy = deepcopy(sim)
        copy.reserve2[0] = halves
        copy.hands[0] = np.eye(5)[level]
        copy.energy2 = copy.total()
        return float(bill.observed(copy, 0))

    p, q = sharp(37, 0), sharp(37, 1)
    moved = deepcopy(sim)
    contact(moved, 0, 6)
    mixed = float(bill.observed(moved, 6))
    chi = (mixed - p) / (q - p)
    return dict(
        start=sharp(38, 0),
        peer=sharp(38, 4),
        p=p,
        q=q,
        final_ground=sharp(36, 0),
        final_one=sharp(36, 1),
        mixed=mixed,
        chi=chi,
        delta=log(q / p),
    )


def predict(c):
    # The real overlap of the two oblique excited projections in the port frame.
    g = law.ports.N[1]
    rays = [law.ports.P[i, :3, :3] @ g for i in (0, 5)]
    a = 2 / 5
    for v in rays:
        near(float(np.vdot(g, v).real), a)
    overlap = 3 * (sqrt(5) - 1) / 50
    near(float(np.vdot(rays[0] - a * g, rays[1] - a * g).real), overlap)
    theta = acos(1 - c["chi"] / (2 * a * (1 - a)))
    near(theta, pi / 6)
    p, q = c["p"], c["q"]
    cross = 2 * (1 - 2 * a) * sin(theta) * (1 - cos(theta))
    ground_gap = 8 * sqrt(p * q) * sin(c["delta"]) * overlap * cross
    weight = 2 * p + 4 * c["mixed"]
    ready_gap = (c["final_ground"] - c["final_one"]) * ground_gap / weight
    admission = (13 / 335) * (13 / 250) * c["start"] * c["peer"] ** 2 * weight
    factor = 2 * (13 / 420) * c["peer"] * admission
    return dict(
        theta=theta,
        overlap=overlap,
        ground_gap=ground_gap,
        admission=admission,
        ready_gap=ready_gap,
        factor=factor,
        move_gap=factor * ready_gap,
    )


def verify():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    graph = law.graph()
    ports = adjacency(graph)
    c = calibration(graph)
    prediction = predict(c)
    blank = panel(graph, ports)
    upper = panel(graph, ports, upper=True)
    zero = panel(graph, ports, instrument=NoPhase)
    reverse = panel(graph, ports, instrument=ReversedPhase)
    for name, other in (("double", "vacancy"), ("vacancy", "double")):
        near(blank[name]["admission"], prediction["admission"])
        near(blank[name]["move"], prediction["factor"] * blank[name]["ready"])
        for key in ("ready", "move", "hold"):
            near(blank[name][key], reverse[other][key])
            for control in (zero, upper):
                near(control[name][key], control[other][key])
    for key in ("ready", "move"):
        gap = blank["double"][key] - blank["vacancy"][key]
        expected = prediction[key + "_gap"]
        assert expected < 0 and abs(gap / expected - 1) < 1e-8
    written = {}
    for direction in (1, -1):
        row = panel(graph, ports, writer=direction)
        gap = row["double"]["move"] - row["vacancy"]["move"]
        assert gap * direction > 0
        written[str(direction)] = row
    return dict(
        blank=blank,
        upper=upper,
        no_phase=zero,
        reversed_phase=reverse,
        written=written,
        calibration=c,
        prediction=prediction,
    )


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
