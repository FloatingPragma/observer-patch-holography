"""Verify full-screen work intervals with integer flow, energy and rotor checks."""

from collections import defaultdict
from fractions import Fraction
import gzip
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CONTACT = run_path(str(HERE / "contacts.py"))
SCALE, GROUND = CONTACT["SCALE"], CONTACT["GROUND"]
PAIRS = tuple(combinations(CONTACT["CENTRES"], 2))
# Placement-one barrier from the complete-screen capacity proof.
GREEN_ROW_BOUND = 1510


def potentials(nodes, integers):
    assert len(integers) == len(nodes) and all(type(v) is int for v in integers)
    return {**dict(zip(nodes, integers, strict=True)), GROUND: 0}


def unit_flow_energy(edges, voltage, demand):
    """Correct the rounded flow on a spanning tree to exactly one unit."""
    flow = [voltage[u] - voltage[v] for u, v in edges]
    remaining = defaultdict(int, demand)
    graph = defaultdict(list)
    for i, (u, v) in enumerate(edges):
        graph[u].append((v, i, 1))
        graph[v].append((u, i, -1))
        remaining[u] -= flow[i]
        remaining[v] += flow[i]
    root = GROUND if GROUND in graph else min(graph)
    tree = {root: None}
    visiting = [root]
    for u in visiting:
        for v, i, orientation in graph[u]:
            if v not in tree:
                tree[v] = (u, i, -orientation)
                visiting.append(v)
    assert len(tree) == len(graph)
    for u in reversed(visiting[1:]):
        v, i, sign = tree[u]
        flow[i] += sign * remaining[u]
        remaining[v] += remaining[u]
    assert remaining[root] == 0
    div = defaultdict(int)
    for (u, v), value in zip(edges, flow, strict=True):
        div[u] += value
        div[v] -= value
    assert all(value == demand.get(u, 0) for u, value in div.items())
    return Fraction(sum(value**2 for value in flow), SCALE**2)


def certificate(neighbours, nodes, wired, free, pair, lo_values, hi_values):
    left, right = pair
    demand = {left: SCALE, right: -SCALE}
    phi = potentials(nodes, lo_values)
    power = sum((phi[u] - phi[v]) ** 2 for u, v in wired)
    lower = Fraction(2 * SCALE * (phi[left] - phi[right]) - power, SCALE**2)
    upper = unit_flow_energy(free, potentials(nodes, hi_values), demand)
    assert 0 < lower <= upper

    # L phi on the entire support and its first working neighbours. Everything
    # outside this finite union has phi=0 and all its neighbours have phi=0.
    residual = defaultdict(int, demand)
    for u, row in neighbours.items():
        residual[u] -= 3 * phi[u]
        for v in row:
            if v != GROUND:
                residual[v] += phi[u]
    residual_norm = Fraction(sum(map(abs, residual.values())), SCALE)

    width = 0
    for u in neighbours.keys() | residual.keys():
        row = neighbours.get(u)
        if row is None:
            row = tuple(CONTACT["GRID"]["door"](202, u, k)[0] for k in range(3))
        values = [phi.get(v, 0) for v in row]
        width += max(abs(3 * v - sum(values)) for v in values)
    door_error = Fraction(width, 3 * SCALE)
    coefficient = door_error + 4 * GREEN_ROW_BOUND * residual_norm
    return lower, upper, coefficient


def audit(records):
    assert set(records) == {"24", "48", "72"}
    # The stipulated full-size placement has no protected collecting home.
    assert all(h % 257 != 139 for h in CONTACT["GRID"]["protected"](202))
    all_bounds = {}
    for radius in (24, 48, 72):
        neighbours = CONTACT["nearby"](radius)
        nodes = sorted(neighbours)
        wired = CONTACT["network"](neighbours, True)
        free = CONTACT["network"](neighbours, False)
        data = records[str(radius)]
        assert (
            set(data) == {"free", "wired"}
            and len(data["free"]) == len(data["wired"]) == 3
        )
        bounds = {}
        for pair, lo_values, hi_values in zip(
            PAIRS, data["wired"], data["free"], strict=True
        ):
            bounds[pair] = certificate(
                neighbours, nodes, wired, free, pair, lo_values, hi_values
            )
        all_bounds[radius] = bounds
    return all_bounds


def main():
    with gzip.open(HERE / "potentials.json.gz", "rt") as stream:
        bounds = audit(json.load(stream))
    for radius, rows in bounds.items():
        for pair, (lower, upper, error) in rows.items():
            print(
                radius,
                pair,
                "limiting interval",
                float(lower),
                float(upper),
                "finite N coefficient",
                float(error),
            )
    return bounds


if __name__ == "__main__":
    assert __debug__
    main()
