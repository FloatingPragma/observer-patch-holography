"""Conditional dipole range predictions using contact-derived bearings."""

from collections import deque
from fractions import Fraction as F
import json
from math import acos, sqrt
from pathlib import Path

import numpy as np

from ..geometry.ball import bearings
from ..receipts import same
from .field import real_flow

RECEIPT = Path(__file__).with_suffix(".json")
POSITIVE = 13
NEGATIVE = 0


def shortest_paths(neighbours, distance, start, end):
    if start == end:
        return [[end]]
    return [
        [start, *tail]
        for neighbour in sorted(neighbours[start])
        if distance[neighbour, end] == distance[start, end] - 1
        for tail in shortest_paths(neighbours, distance, neighbour, end)
    ]


def independent_current(graph, neighbours, distance):
    """Equal weights over shortest paths, determined before the work comparison."""
    mesh, inc, cycles = graph
    edges = {tuple(map(int, pair)): k for k, pair in enumerate(mesh.pair)}
    paths = shortest_paths(neighbours, distance, NEGATIVE, POSITIVE)
    assert len(paths) == 6 and all(len(path) == 6 for path in paths)
    sums = np.zeros(len(edges), dtype=int)
    work_sums = np.zeros(len(edges), dtype=int)
    for path in paths:
        flow = np.zeros(len(edges), dtype=int)
        for a, b in zip(path, path[1:]):
            edge = edges[tuple(sorted((a, b)))]
            flow[edge] += int(inc[b, edge])
        assert np.max(abs(cycles.T @ flow)) <= 2
        # For a matched probe, keep the incoming signed edge fixed
        # and reverse the unit gain. These are the ledger's two predictions.
        forward = (flow - 1) ** 2 - flow**2
        reverse = (flow + 1) ** 2 - flow**2
        np.testing.assert_array_equal(reverse - forward, 4 * flow)
        sums += flow
        work_sums += reverse - forward
    np.testing.assert_array_equal(work_sums, 4 * sums)
    mean = np.array([F(int(x), len(paths)) for x in sums], dtype=object)
    source = np.zeros(mesh.n, int)
    source[POSITIVE], source[NEGATIVE] = 1, -1
    np.testing.assert_array_equal(inc @ mean, source)
    np.testing.assert_array_equal(cycles.T @ mean, 0)

    # Recover the zero-mean potential by integrating the independently
    # selected average work contrast. All loops must close.
    phi = [None] * mesh.n
    phi[POSITIVE] = F(0)
    pending = deque([POSITIVE])
    while pending:
        a = pending.popleft()
        for b in neighbours[a]:
            edge = edges[tuple(sorted((a, b)))]
            value = phi[a] - int(inc[a, edge]) * mean[edge]
            if phi[b] is None:
                phi[b] = value
                pending.append(b)
            else:
                assert value == phi[b]
    values = np.array([x - sum(phi) / mesh.n for x in phi], dtype=object)
    np.testing.assert_array_equal(inc.T @ values, mean)
    return paths, mean, values


def conditional_range(n, distance, potential):
    """Fit one source amplitude using shell 1 and hold out the next shell."""
    cosines = n @ n[POSITIVE]
    np.testing.assert_allclose(n[POSITIVE], -n[NEGATIVE], atol=1e-12, rtol=0)
    expected = np.array([1, sqrt(5) / 3, 1 / 3, -1 / 3, -sqrt(5) / 3, -1])
    np.testing.assert_allclose(
        cosines, expected[distance[POSITIVE]], atol=1e-12, rtol=0
    )
    shells = [np.flatnonzero(distance[POSITIVE] == i) for i in range(6)]
    # The point-source and sink centres are singular for both trial laws.
    # No finite-core parameter is inferred from these comparisons.
    interior = [shell[0] for shell in shells[1:-1]]
    plus = np.linalg.norm(n[interior] - n[POSITIVE], axis=1)
    minus = np.linalg.norm(n[interior] - n[NEGATIVE], axis=1)
    theta = np.array([acos(cosines[i]) for i in interior])
    flat = 1 / plus - 1 / minus
    round_curve = np.cos(theta) / np.sin(theta)
    np.testing.assert_allclose(flat, -flat[::-1], atol=1e-12, rtol=0)
    np.testing.assert_allclose(round_curve, -round_curve[::-1], atol=1e-12, rtol=0)

    observed = np.array([float(potential[i]) for i in range(1, 5)])
    observed_ratio = F(potential[2], potential[1])
    assert observed_ratio == F(1, 3)
    models = {}
    for name, shape, formula in (
        ("flat_chord", flat, 1 - 1 / sqrt(2)),
        ("round_K1", round_curve, 1 / sqrt(10)),
    ):
        factor = observed[0] / shape[0]
        prediction = factor * shape
        ratio = shape[1] / shape[0]
        assert abs(ratio - formula) < 1e-12
        assert abs(ratio - float(observed_ratio)) > 0.01
        models[name] = dict(
            amplitude_shell1=float(factor),
            shell2_to_shell1=float(ratio),
            shell2_ratio_residual=float(observed_ratio) - float(ratio),
            predicted_shells1_to4=prediction.tolist(),
            observed_shell2_minus_prediction=float(observed[1] - prediction[1]),
        )
    return dict(
        shell_sizes=[len(s) for s in shells],
        cosines=expected.tolist(),
        interior_angles=theta.tolist(),
        interior_positive_chords=plus.tolist(),
        interior_negative_chords=minus.tolist(),
        observed_shell2_to_shell1=str(observed_ratio),
        conditional_predictions=models,
    )


def collect(work_potential=None):
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    if work_potential is None:
        from . import dipole

        work_potential = dipole.verify()["work_potential"]
    graph, neighbours, n = bearings()
    distance, differences = real_flow(graph)
    paths, mean, values = independent_current(graph, neighbours, distance)
    shells = [np.flatnonzero(distance[POSITIVE] == i) for i in range(6)]
    dipole = [F(x) for x in work_potential]
    assert len(dipole) == 6
    assert all(
        all(values[j] == dipole[i] for j in shell) for i, shell in enumerate(shells)
    )
    # Green's resistance difference recovers the same independently
    # selected current. The two terminals are opposite in this graph.
    resistance = [F(x) for x in differences]
    green = [(resistance[5 - i] - resistance[i]) / 2 for i in range(6)]
    assert green == dipole
    return dict(
        positive_home=POSITIVE,
        negative_home=NEGATIVE,
        shortest_paths=paths,
        path_current_by_native_edge=[str(v) for v in mean],
        normalized_work_potential=[str(x) for x in dipole],
        green_dipole=[str(x) for x in green],
        **conditional_range(n, distance, dipole),
    )


def verify(work_potential=None):
    result = collect(work_potential)
    if not same(result, json.loads(RECEIPT.read_text())):
        raise ValueError("Range comparison changed")
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
