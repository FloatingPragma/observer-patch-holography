"""Reconstruct a conditioned static potential from price and readiness comparisons."""

from collections import deque
from fractions import Fraction as F
from itertools import pairwise
import json
from math import exp, log, log10, prod
from pathlib import Path

import numpy as np

from .. import candidate as d
from ..quantum.instrument import Branch, event
from ..receipts import same
from . import green
from .encounter import shortest_paths
from .release import touch

RECEIPT = Path(__file__).with_suffix(".json")
ORIENTED = F(13, 1200)


def approach(neighbours, start, edge):
    """Never step on the tested edge. Visit 13 only for a test incident to it."""
    queue = deque([(start,)])
    visited = {start}
    while queue:
        path = queue.popleft()
        if path[-1] == edge[0]:
            return path
        for j in neighbours[path[-1]]:
            if j in visited or (j == 13 and 13 not in edge):
                continue
            if set(edge) == {path[-1], j}:
                continue
            visited.add(j)
            queue.append(path + (j,))
    raise AssertionError(edge)


def lottery(sim, path):
    """Source alone. Marginalize all terminal work and phase tags at each single."""
    assert d.INITIAL2 == 38 and F(str(d.OFFER_WEIGHTS[0])) / 60 == ORIENTED
    factors = [touch(sim, set(path[k:])) for k in range(len(path) - 1)]
    coefficient = prod(ORIENTED / x for x in factors)
    prices = sum(38 - k / 2 for k in range(5))
    weight = float(coefficient) * exp(d.BETA * (10 * d.GAMMA - prices))
    return dict(touch=[str(x) for x in factors], coefficient=str(coefficient), probability=weight)


def measure(graph, route, walk, t, mode, cache):
    loads = np.ones(20, int)
    loads[walk[0]] += t
    if mode != "stationary":
        loads[0] += 1
    loads[13] += {"stationary": 1, "cancel": -1, "live": 0}[mode]
    sim = d.ExponentialRepair(loads, *graph)
    sim.hands[:] = np.eye(5)[4]
    offers = []
    weight = 1.0
    ticks = [0] * 20

    def ask(i, j, kind):
        nonlocal weight
        pair = sorted((i, j))
        bit = int(sim.load[pair[0]] < sim.load[pair[1]]) if kind != "waiting" else 0
        op = event(sim, pair, bit)
        key = {"waiting": (1, 1), "odd": (0, 0, 2, 4), "strict": (0, 0, 2, 2, 4, 4)}[kind]
        row, answers = sim.compare(op, Branch(key))
        assert row["outcome"] == kind
        if offers:
            assert set(pair).intersection(offers[-1])
        offers.append(pair)
        weight *= prod(a["probabilities"][k] for a, k in zip(answers, key, strict=True))
        if kind != "waiting":
            assert sim.load[i] == 1
            ticks[i] += 1
            ticks[j] += 1
        return row, answers

    if mode != "stationary":
        for i, j in pairwise(route):
            ask(i, j, "strict" if mode == "cancel" and j == 13 else "odd")
    assert sim.load[13] == (1 if mode == "cancel" else 2)
    ask(13, walk[0], "waiting")
    for i, j in pairwise(walk[:-1]):
        assert sim.load[i] == 1 + t and sim.load[j] == 1
        ask(i, j, "odd")
    i, j = walk[-2:]
    assert i < j and sim.load[i] == 1 + t and sim.load[j] == 1
    row, answers = ask(i, j, "odd")
    paid2 = sum(row["before"]["reserve2"]) - sum(row["after"]["reserve2"])
    assert paid2 % 2 == 0 and sim.load[j] == 1 + t
    # On the receiving home the readiness probability is independent of the next setting.
    p_in = answers[0]["probabilities"][0]
    _, reports = sim.compare(event(sim, (i, j), 0, "reserve"), Branch((0, 0)))
    p_out = reports[1]["probabilities"][0]
    inferred = 2 * log(p_out / p_in) / d.BETA
    assert abs(inferred - paid2 / 2) < 1e-11

    active = set()
    for pair in reversed(offers):
        active.update(pair)
        key = frozenset(active)
        if key not in cache:
            cache[key] = float(ORIENTED / touch(sim, active))
        weight *= cache[key]
    assert weight > 0
    return paid2 // 2, log10(weight), abs(inferred - paid2 / 2), (ticks[i], ticks[j])


def scan(graph, neighbours, paths):
    pairs = graph[0].pair.tolist()
    cache, records, values, weights, errors = {}, [], [], [], []
    for path in paths:
        start = min(set(neighbours[13]) - set(path))
        costs = []
        for edge in pairs:
            walk = approach(neighbours, start, edge) + (edge[1],)
            modes = ["cancel"] if 13 in edge else ["cancel", "live", "stationary"]
            for mode in modes:
                arms = [measure(graph, path, walk, t, mode, cache) for t in (-1, 1)]
                minus, plus = (a[0] for a in arms)
                assert arms[0][3] == arms[1][3] and minus + plus == 2 and (minus - plus) % 4 == 0
                weights.extend(a[1] for a in arms)
                errors.extend(a[2] for a in arms)
                if mode == "cancel":
                    costs.append([minus, plus])
                elif mode == "live":
                    assert costs[-1] == [minus, plus]
                else:
                    assert minus == plus == 1
        records.append(dict(route=list(path), start=start, costs=costs))
        values.append([(a - b) // 4 for a, b in costs])
    assert len(weights) == 6 * 2 * (30 + 27 + 27)
    return np.array(values).T, dict(
        order=pairs,
        routes=records,
        histories=len(weights),
        max_ready_error=max(errors),
        log10_weight_range=[min(weights), max(weights)],
    )


def route_controls(graph, paths, measured):
    """Show the rank of the face sums by elimination over the rationals."""
    mesh, inc, cycles = graph
    controls = {}
    for end in [1, 2, 9, 18, 13]:
        routes = [path for path in paths if path[-1] == end]
        n = len(routes)
        flows = np.zeros((len(mesh.pair), n), int)
        for k, path in enumerate(routes):
            for i, j in pairwise(path):
                ix = mesh.pair.tolist().index(sorted((i, j)))
                flows[ix, k] = inc[j, ix]
        if end == 13:
            np.testing.assert_array_equal(flows, measured)
        faces = cycles.T @ flows
        assert np.all(np.max(abs(faces), axis=0) <= 2)
        rank = 0
        basis = {}
        for row in faces:
            coeff = [F(int(x)) for x in row]
            for j, first in enumerate(coeff):
                if not first:
                    continue
                if j not in basis:
                    basis[j] = [v / first for v in coeff]
                    rank += 1
                    break
                for a, pivot in enumerate(basis[j]):
                    coeff[a] -= first * pivot
        total = flows.sum(axis=1)
        curl = F(int(max(abs(cycles.T @ total))), n)
        assert rank == n - int(end == 13) and (curl == 0) == (end == 13)
        controls[str(end)] = dict(
            distance=len(routes[0]) - 1,
            paths=n,
            face_rank=rank,
            max_mean_curl=str(curl),
            mean_flow_squared=str(F(int(total @ total), n**2)),
        )
    return controls


def integrate(graph, neighbours, measured):
    mesh, inc, cycles = graph
    count = measured.shape[1]
    total = measured.sum(axis=1)
    assert count == 6 and not (cycles.T @ total).any()
    poles = np.zeros(20, int)
    poles[13], poles[0] = count, -count
    np.testing.assert_array_equal(inc @ total, poles)
    values = {13: 0}
    distance = {13: 0}
    queue = deque([13])
    while queue:
        i = queue.popleft()
        for j in neighbours[i]:
            edge = mesh.pair.tolist().index(sorted((i, j)))
            proposed = values[i] - int(inc[i, edge] * total[edge])
            if j not in values:
                values[j] = proposed
                distance[j] = distance[i] + 1
                queue.append(j)
            assert values[j] == proposed
    assert len(values) == 20
    offset = F(sum(values.values()), 20)
    profile = []
    for r in range(6):
        shell = {(v - offset) / count for i, v in values.items() if distance[i] == r}
        assert len(shell) == 1
        profile.append(shell.pop())
    return profile


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    graph = d.graph()
    pairs = graph[0].pair.tolist()
    neighbours = [sorted(i + j - h for i, j in pairs if h in (i, j)) for h in range(20)]
    paths = list(shortest_paths(neighbours, 0))
    routes = [p for p in paths if p[-1] == 13]
    base = d.LocalRepair(np.ones(20, int), *graph)
    weights = [lottery(base, path) for path in routes]
    assert len(routes) == 6 and all(w == weights[0] for w in weights)
    pulse = green.verify()
    p = exp(-d.BETA * (3 - d.GAMMA))
    holder = pulse["readings_at_0"]["holder"]
    predicted = [p * (holder[5 - i] - holder[i]) / 39 for i in range(6)]
    measured, records = scan(graph, neighbours, routes)
    potential = integrate(graph, neighbours, measured)
    np.testing.assert_allclose(predicted, list(map(float, potential)), atol=1e-11, rtol=0)
    return dict(
        source_path=weights[0],
        selection="1/6",
        work_potential=list(map(str, potential)),
        holder_prediction=predicted,
        controls=route_controls(graph, paths, measured),
        probes=records,
    )


def verify():
    data = collect()
    if not same(data, json.loads(RECEIPT.read_text())):
        raise ValueError("Probe reconstruction changed")
    return data


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
