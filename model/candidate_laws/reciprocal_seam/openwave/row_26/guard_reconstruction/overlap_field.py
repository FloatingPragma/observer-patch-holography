"""Bound the joint birth energy on a minimum-energy electric reference using local records."""

from fractions import Fraction as Q
from itertools import product

import networkx as nx
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import spsolve

from ....electric import repair_terms
from ..signed_loop import require


def test_shell(paths, at, first, second):
    nodes = sorted(paths)
    index = {u: i for i, u in enumerate(nodes)}
    g = nx.Graph()
    g.add_nodes_from(nodes)
    g.add_edges_from((u, v) for u in nodes for v in at(u) if v in paths)
    edges = sorted((min(u, v), max(u, v)) for u, v in g.edges)
    L = csr_matrix(nx.laplacian_matrix(g, nodelist=nodes))
    boundary = {u for u in nodes if any(v not in paths for v in at(u))}
    root = min(nodes)
    tree = list(nx.bfs_edges(g, root, sort_neighbors=sorted))
    denominator = 2**32
    answers = []
    for polarity in (1, -1):
        demand = {u: 0 for u in nodes}
        for (a, b), w in zip((first, second), (1, polarity), strict=True):
            demand[a] += w
            demand[b] -= w

        def potential(pinned):
            live = np.array([u not in pinned for u in nodes])
            values = np.zeros(len(nodes))
            values[live] = spsolve(
                L[live][:, live], [demand[u] for u in nodes if u not in pinned]
            )
            return {
                u: Q(int(round(values[index[u]] * denominator)), denominator)
                for u in nodes
            }

        # Trial potential extends by zero outside. The dual energy is a lower
        # bound on the squared flux norm of any feasible global solution.
        p = potential(boundary or {root})
        lo = 2 * sum(demand[u] * p[u] for u in nodes) - sum(
            (p[u] - p[v]) ** 2 for u, v in edges
        )
        # An exactly divergence-corrected finite flow extends by zero. Its
        # squared norm is an upper bound even with unknown exterior wiring.
        p = potential({root})
        flow = {(u, v): p[u] - p[v] for u, v in edges}
        residual = demand.copy()
        for (u, v), f in flow.items():
            residual[u] -= f
            residual[v] += f
        for parent, u in reversed(tree):
            seam = min(u, parent), max(u, parent)
            flow[seam] += residual[u] * (1 if u < parent else -1)
            residual[parent] += residual[u]
            residual[u] = 0
        div = {u: 0 for u in nodes}
        for (u, v), f in flow.items():
            div[u] += f
            div[v] -= f
        require(
            div == demand and not any(residual.values()),
            "Infeasible current certificate",
        )
        hi = sum(f * f for f in flow.values())
        require(lo <= hi, "Invalid variational ordering")
        answers.append((lo, hi))
    plus, minus = answers
    # Each birth has signed mean increment +/-3/2. Comparing equally likely
    # agreeing versus opposite orientations changes the product by 9/2.
    return [Q(-9, 8) * (plus[1] - minus[0]), Q(-9, 8) * (plus[0] - minus[1])]


def whole_sphere_read(paths, at, schedule, donors):
    nodes = sorted(paths)
    ix = {u: i for i, u in enumerate(nodes)}
    g = nx.Graph()
    g.add_nodes_from(nodes)
    g.add_edges_from((u, v) for u in nodes for v in at(u))
    require(set(g) == set(nodes), "Missing part of the complete source component")
    edges = sorted((min(u, v), max(u, v)) for u, v in g.edges)
    L = csr_matrix(nx.laplacian_matrix(g, nodelist=nodes))
    items = {}
    for signs in product(range(2), repeat=2):
        demand = np.zeros(len(nodes))
        for u in donors:
            demand[ix[u]] = 1
        branches = []
        for s, (a, b) in zip(signs, (schedule[2], schedule[4]), strict=True):
            double = a if s else b
            demand[ix[double]] = -3
            branches.append(
                [
                    (e.flux, float(e.amplitude) ** 2)
                    for e in repair_terms(6 if s else 0, 0 if s else 6)
                ]
            )
        potential = np.zeros(len(nodes))
        potential[1:] = spsolve(L[1:, 1:], demand[1:])
        require(
            max(abs(L @ potential - demand)) < 1e-10,
            "Minimum reference fails Gauss law",
        )
        base = {(u, v): potential[ix[u]] - potential[ix[v]] for u, v in edges}
        expected = 0
        for left, right in product(*branches):
            field = base.copy()
            for (a, b), receipt in zip(
                (schedule[2], schedule[4]), (left, right), strict=True
            ):
                field[min(a, b), max(a, b)] += receipt[0] * (1 if a < b else -1)
            expected += sum(x * x for x in field.values()) * left[1] * right[1] / 2
        items[signs] = expected
    return (items[0, 0] + items[1, 1] - items[1, 0] - items[0, 1]) / 2


def measure(at, roles, booking, neighbourhood, *, complete=False, donors=()):
    schedule = booking(roles)
    readings = []
    for radius in range(2, 20):
        paths = neighbourhood(roles[2], at, radius)
        bounds = test_shell(paths, at, schedule[2], schedule[4])
        readings.append(
            dict(radius=radius, owners=len(paths), energy_bounds=list(map(str, bounds)))
        )
        if bounds[1] < 0:
            break
    require(bounds[1] < 0, "Local exterior uncertainty includes zero")
    result = dict(
        shells=readings,
        first_resolving_radius=radius,
        certified_interval=list(map(str, bounds)),
    )
    if complete:
        all_paths = neighbourhood(roles[2], at, 320)
        precise = test_shell(all_paths, at, schedule[2], schedule[4])
        direct = whole_sphere_read(all_paths, at, schedule, donors)
        require(
            float(precise[0]) - 1e-10 <= direct <= float(precise[1]) + 1e-10,
            "Global branch census missed certified interval",
        )
        result.update(
            global_component_owners=len(all_paths),
            whole_component_interval=list(map(str, precise)),
            independently_computed_energy_change=round(direct, 12),
        )
    return result
