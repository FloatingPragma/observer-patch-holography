"""What electric footprint can conserve field energy plus a two-address price?"""

from fractions import Fraction as F
from math import pi
import networkx as nx
import sympy as sp

from ...source import check_chart
from ...research.free_records.box import cli
from ..joint_field.vacuum import source


def matrices():
    chart = source.sphere_chart(
        f"level1-seed{source.SEED}", "registered", *source.archive(1)
    )
    c = sp.zeros(len(chart.seams), chart.faces)
    d = sp.zeros(len(chart.owners), len(chart.seams))
    for i, (a, b) in enumerate(chart.seams):
        d[chart.owners.index(a), i] = 1
        d[chart.owners.index(b), i] = -1
    for j, face in enumerate(chart.curl):
        for i, w in face.items():
            c[i, j] = w
    k = c * sp.diag(*[sp.Rational(1, 9) / x for x in chart.areas]) * c.T
    assert (d * k).is_zero_matrix and k == k.T
    return chart, d, k, k - k * k / 4


def loops(chart, inside):
    graph = nx.Graph([chart.seams[i] for i in inside])
    cycles = nx.cycle_basis(graph)
    cols = sp.zeros(len(chart.seams), len(cycles))
    for j, cycle in enumerate(cycles):
        for a, b in zip(cycle, cycle[1:] + cycle[:1], strict=True):
            cols[chart.index[min(a, b), max(a, b)], j] = 1 if a < b else -1
    assert len(cycles) == len(inside) - len(graph) + nx.number_connected_components(
        graph
    )
    return graph, cols


def solve(chart, d, k, g, i):
    pair = chart.seams[i]
    inside = [j for j, e in enumerate(chart.seams) if k[j, i] or set(e) & set(pair)]
    far = sorted(set(range(k.rows)) - set(inside))
    graph, n = loops(chart, inside)
    assert (d * n).is_zero_matrix
    # Find a linear combination of remote accelerations that removes
    # every circulation supported by the near seams.
    basis = (g * n).row_join(g[:, i])[far, :]
    # Pivot in decreasing residual norm for a less noise-sensitive witness.
    order = []
    work = basis
    for _ in range(basis.cols):
        best = max(range(len(far)), key=lambda r: work[r, :].dot(work[r, :]))
        v = work[best, :]
        if not v.dot(v):
            break
        order.append(best)
        work = work - (work * v.T) * v / v.dot(v)
    order += sorted(set(range(len(far))) - set(order))
    basis = basis[order, :]
    far = [far[j] for j in order]
    row = dict(edge=list(pair), near=len(inside), cycles=n.cols)
    right = sp.zeros(basis.cols, 1)
    right[-1] = 1
    aug, pivots = basis.T.row_join(right).rref()
    if len(far) in pivots:
        assert basis.rank() == basis[:, :-1].rank()
        return dict(**row, proved=False)
    beta = sp.zeros(k.rows, 1)
    for j, p in enumerate(pivots):
        beta[far[p]] = aug[j, -1]
    grad = g * beta
    assert grad[i] == 1 and (grad.T * n).is_zero_matrix
    # Continue the near gradient by zero potential on all other vertices.
    potentials = {}
    for comp in nx.connected_components(graph):
        first = min(comp)
        potentials[first] = 0
        for a, b in nx.bfs_edges(graph, first):
            edge = chart.index[min(a, b), max(a, b)]
            potentials[b] = potentials[a] - (1 if a < b else -1) * grad[edge]
    q = sp.Matrix([potentials.get(a, 0) for a in chart.owners])
    gamma = grad - d.T * q
    assert all(not gamma[j] and not beta[j] for j in inside)

    def sparse(vec):
        return [[j, str(x)] for j, x in enumerate(vec) if x]

    witness = dict(**row, proved=True, beta=sparse(beta))
    if pair == (10, 11):
        witness.update(potential=sparse(q), gamma=sparse(gamma))
    return witness


def read(mounted=False):
    record = check_chart(mounted)
    c, d, k, g = matrices()
    cases = [solve(c, d, k, g, i) for i in range(k.rows)]
    i = c.index[10, 11]
    trial = cases[i]
    assert trial["proved"]
    # Bound the second commutator by five times a uniform first-moment error.
    h = F(79, 100)
    b = F(47, 100)
    assert F(22, 28) ** 2 + F(1, 24) ** 2 < h * h
    assert F(20 * 32, 54**2) < b * b
    var = h * h + b * b
    assert var**2 + (2 * h + 1) ** 2 * b * b + 2 * b**4 < (F(5, 2) - var) ** 2
    norm = 5 * sum(abs(F(x)) for _, x in trial["beta"]) + sum(
        abs(F(x)) for _, x in trial["gamma"]
    )
    return dict(
        manifest=record["manifest_sha256"],
        seams=list(map(list, c.seams)),
        owners=list(c.owners),
        certified=sum(x["proved"] for x in cases),
        bridges=c.bridges,
        launch=i,
        weight=str(norm),
        conservative_floor=str(3 / norm),
        floor_using_pi=3 * (pi / 2 - 0.5) / float(norm),
        tests=cases,
    )


if __name__ == "__main__":
    cli(read, __file__)
