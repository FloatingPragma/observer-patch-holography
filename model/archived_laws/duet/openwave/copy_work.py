"""Separate work of two returning signs from work stored in their common path."""

from copy import deepcopy
from itertools import product
import json
from math import exp, log, log10, prod
from pathlib import Path

import numpy as np

from .. import candidate as d
from ..quantum.instrument import Branch, event
from ..receipts import same
from . import pair_energy
from .encounter import shortest_paths
from .loop import move

RECEIPT = Path(__file__).with_suffix(".json")
BELT = (6, 15, 5, 19, 9, 18, 8, 17, 7, 16)
CAPS = ((0, 1, 2, 3, 4, 0), (13, 14, 10, 11, 12, 13))


def stable_circuits(graph):
    """Extrema of an integral face potential need three neighbours inside."""
    mesh, divergence, cycles = graph
    signs = np.array(list(product((1, -1), repeat=12)))
    choices = signs[~np.any(signs @ cycles.T, axis=1)]
    assert len(choices) == 2
    c = cycles * choices[0]
    adjacency = 5 * np.eye(12, dtype=int) - c.T @ c
    assert np.all((adjacency == 0) | (adjacency == 1))
    assert np.all(adjacency.sum(axis=1) == 5)
    subsets = (signs[1:-1] + 1) // 2
    possible = subsets[np.all(subsets @ adjacency >= 3 * subsets, axis=1)]
    sizes = possible.sum(axis=1)
    assert sizes.min() == 6
    extremes = possible[sizes == 6]
    assert len(extremes) == 12
    fields = extremes @ c.T
    assert np.all(fields @ divergence.T == 0)
    assert np.all(abs(fields @ c).max(axis=1) == 2)
    assert np.all((fields**2).sum(axis=1) == 10)
    for field in fields:
        # Check connectivity to exclude two separate pentagons of the same cost.
        edges = mesh.pair[field != 0]
        vertices, counts = np.unique(edges, return_counts=True)
        assert len(vertices) == 10 and np.all(counts == 2)
        visited = {vertices[0]}
        for _ in range(10):
            for a, b in edges:
                if a in visited or b in visited:
                    visited.update([a, b])
        assert len(visited) == 10
    sums = (fields[:, None, :] + fields).reshape(-1, len(mesh.pair))
    bills = (sums**2).sum(axis=1)
    values, counts = np.unique(bills, return_counts=True)
    assert values.tolist() == [0, 16, 24, 40] and counts.tolist() == [12, 60, 60, 12]
    assert np.all(abs(sums[bills > 0] @ c).max(axis=1) == 4)
    return dict(
        proper_sets=len(subsets),
        possible_sizes=sorted(set(sizes.tolist())),
        signed_circuits=len(fields),
        ordered_sums=dict(zip(map(str, values), counts.tolist(), strict=True)),
    )


def relax(sim, faces):
    """Match successful releases before any further load displacement."""
    released = []
    for face in faces:
        op = d.Opportunity("face", face, 0)
        row, _ = sim.compare(op, Branch([0] * 5))
        assert row["outcome"] == "released"
        gain = sum(row["after"]["reserve2"]) - sum(row["before"]["reserve2"])
        assert gain > 0 and gain % 2 == 0
        released.append(gain // 2)
    assert max(abs(sim.cycles.T @ sim.electric)) <= 2
    left = int(sim.electric @ sim.electric)
    assert left + sum(released) == 40
    return dict(faces=faces, payments=released, returned=sum(released), remaining=left)


def circuit(home, direction):
    k = BELT.index({0: 6, 13: 18}[home])
    ring = tuple(BELT[(k + i * direction) % 10] for i in range(11))
    return (home, *ring, home)


def next_tick(sim):
    """Home 13's marginal on a reserve offer with 12. Sum over both peer answers."""
    op = event(sim, [12, 13], 0, kind="reserve")
    joint = np.zeros((2, 2))
    for a, b in product((0, 1), repeat=2):
        _, reports = deepcopy(sim).compare(op, Branch([a, b]))
        joint[a, b] = prod(r["probabilities"][i] for i, r in zip([a, b], reports, strict=True))
    assert abs(joint.sum() - 1) < 1e-12
    return float(joint[:, 0].sum())


def run(graph, paths, sign):
    """One positive witness for the requested local histories, including sharp detectors."""
    loads = np.ones(20, int)
    starts = [path[0] for path in paths]
    loads[starts] += sign
    sim = d.ExponentialRepair(loads, *graph)
    sim.hands[starts] = np.eye(5)[3]
    opening = next_tick(sim) if 13 in starts else None
    bills = []
    ticks = [0] * 20
    weight = 1.0
    field = np.zeros(30, int)
    for path in paths:
        assert path[-1] == path[0]
        payments = []
        for a, b in zip(path, path[1:]):
            op = move(sim, a, b, sign)
            draw = Branch([0, 0])
            row, reports = sim.compare(op, draw)
            weight *= (d.OFFER_WEIGHTS[0] / 60) * prod(
                r["probabilities"][i] for i, r in zip(draw.indices, reports, strict=True)
            )
            assert row["outcome"] == "odd"
            before, after = row["before"], row["after"]
            i = int(a > b)
            assert before["load"][i] == after["load"][1 - i] == 1 + sign
            assert after["load"][i] == before["load"][1 - i] == 1
            assert field[op.index] == before["electric"][0]
            field[op.index] = after["electric"][0]
            debit = sum(before["reserve2"]) - sum(after["reserve2"])
            assert debit % 2 == 0
            payments.append(debit // 2)
            ticks[a] += 1
            ticks[b] += 1
        assert ticks[path[0]] == 2 and np.array_equal(sim.load, loads)
        bills.append(sum(payments))
    assert weight > 0
    assert sum(bills) == field @ field
    report = dict(
        bills=bills,
        total=sum(bills),
        largest_face_contrast=int(max(abs(sim.cycles.T @ field))),
        log10_ordered_witness=log10(weight),
    )
    if opening is not None:
        assert b == 13
        report.update(
            price_13=int(after["reserve2"][int(b > a)]) / 2,
            opening_ready=opening,
            return_ready=next_tick(sim),
        )
        assert report["price_13"] == 19 - bills[-1] / 2
    if report["total"] == 40:
        report["alternative_continuations"] = [
            relax(deepcopy(sim), [1, 2, 4, 5, 6, 3, 7, 0, 8, 9, 10, 11]),
            relax(deepcopy(sim), [1, 2, 4, 6, 3, 8, 9, 1]),
        ]
        assert [r["remaining"] for r in report["alternative_continuations"]] == [0, 10]
    return field, report


def panel(graph, sign, beta):
    a, b = circuit(0, 1), circuit(13, 1)
    cases = {
        "one_0": [a],
        "one_13": [b],
        "one_13_reverse": [circuit(13, -1)],
        "opposite": [a, circuit(13, -1)],
        "same": [a, b],
        "cap_0": [CAPS[0]],
        "cap_13": [CAPS[1]],
        "disjoint": list(CAPS),
    }
    fields, reports = {}, {}
    for name, paths in cases.items():
        fields[name], reports[name] = run(graph, paths, sign)
    for pair, left, right, cross in [
        ("opposite", "one_0", "one_13_reverse", -20),
        ("same", "one_0", "one_13", 20),
        ("disjoint", "cap_0", "cap_13", 0),
    ]:
        assert np.array_equal(fields[left] + fields[right], fields[pair])
        assert 2 * fields[left] @ fields[right] == cross
        solo, joint = reports[right], reports[pair]
        expected = reports[left]["total"] + solo["total"]
        assert joint["total"] - expected == cross
        ratio = joint["return_ready"] / solo["return_ready"]
        assert abs(ratio - exp(beta * cross / 2)) < 1e-12
        joint.update(solo_sum=expected, excess=cross, ready_ratio=ratio)
    for report in reports.values():
        if "return_ready" in report:
            inferred = 2 * log(report["return_ready"] / report["opening_ready"]) / beta
            assert abs(inferred - report["bills"][-1]) < 1e-12
    assert reports["one_0"]["total"] == reports["one_13"]["total"] == 10
    assert reports["one_0"]["largest_face_contrast"] == 2
    assert reports["opposite"]["largest_face_contrast"] == 0
    assert reports["same"]["largest_face_contrast"] == 4
    assert reports["disjoint"]["total"] == 10
    return reports


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    graph = d.graph()
    pairs = graph[0].pair.tolist()
    neighbours = [sorted(a + b - h for a, b in pairs if h in (a, b)) for h in range(20)]
    lengths = {p[-1]: len(p) - 1 for p in shortest_paths(neighbours, 0)}
    assert lengths[13] == max(lengths.values()) == 5
    beta = pair_energy.verify()["inverse_price"]
    groups = {label: panel(graph, sign, beta) for label, sign in (("double", 1), ("vacancy", -1))}
    for key, row in groups["double"].items():
        for item in row.keys() - {"log10_ordered_witness"}:
            assert same(row[item], groups["vacancy"][key][item])
    return dict(inverse_price=beta, separation=5, stable=stable_circuits(graph), **groups)


def verify():
    result = collect()
    if not same(result, json.loads(RECEIPT.read_text())):
        raise ValueError("Separated return readings changed")
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
