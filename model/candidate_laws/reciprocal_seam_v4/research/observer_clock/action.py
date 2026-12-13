"""Reconstruct an electric record action from the inherited field instrument."""

from fractions import Fraction as F
from hashlib import sha256

import networkx as nx
import sympy as sp

from ....reciprocal_seam.openwave.row_29.forced_step import forced_step as source
from ...source import check_chart
from ..free_records.box import cli


def reconstruct(y, train):
    block = y[train, :]
    assert block.is_symmetric() and block.det() != 0
    return y * block.inv() * y.T


def read(mounted=False):
    record = check_chart(mounted)
    chart = source.sphere_chart(
        f"level1-seed{source.SEED}", "registered", *source.archive(1)
    )
    law = source.face_step(chart)
    graph = nx.Graph(chart.seams)
    assert nx.is_connected(graph)
    n = len(chart.seams)
    held = sorted(chart.index[tuple(sorted(e))] for e in nx.bfs_edges(graph, 0))
    train = sorted(set(range(n)) - set(held))
    assert (len(held), len(train)) == (79, 26)

    def impulse(j):
        # In each trial the fixed source at the two ends balances the
        # outward changes. Read only differences from a blank control.
        start = [F(int(i == j)) for i in range(n)]
        end, _ = source.advance(law, start, [F(0)] * chart.faces)
        assert chart.divergence(start) == chart.divergence(end)
        return [a - b for a, b in zip(start, end, strict=True)]

    y = sp.Matrix([impulse(j) for j in train]).T
    k = reconstruct(y, train)
    assert k[:, train] == y and k == k.T
    assert k[:, held] == sp.Matrix([impulse(j) for j in held]).T
    # An independent sign convention at each link conjugates the action.
    signs = sp.diag(*[(-1) ** i for i in range(n)])
    assert reconstruct(signs * y * signs[train, train], train) == signs * k * signs
    # Erase the last calibrated response. Any nonzero divergence-free
    # vector annihilating the other input directions makes an ambiguity.
    u = y[:, -1] - y[:, :-1] * y[train[:-1], :-1].inv() * y[train[:-1], -1]
    assert u[train[:-1], :] == sp.zeros(len(train) - 1, 1) and u[train[-1]] != 0
    u /= u[train[-1]]
    assert not any(chart.divergence(list(u)).values())
    rival = k + u * u.T / 100
    assert rival[:, train[:-1]] == y[:, :-1] and rival[train[-1], train[-1]] - k[
        train[-1], train[-1]
    ] == sp.Rational(1, 100)
    # New initial face at a non-bridge seam of observer 0. Only the first
    # two electric reports are given to the predictor. Face readings are hidden.
    edge = next(
        i for i, ab in enumerate(chart.seams) if 0 in ab and not chart.bridge(i)
    )
    f = min(j for j, _ in chart.sides[edge])
    e, b = [F(0)] * n, [F(int(i == f)) for i in range(chart.faces)]
    expected = [sp.Matrix(e)]
    series = []
    for tick in range(1, 17):
        e, b = source.advance(law, e, b)
        if tick == 1:
            expected.append(sp.Matrix(e))
        else:
            expected.append(2 * expected[-1] - expected[-2] - k * expected[-1])
        assert expected[-1] == sp.Matrix(e)
        series.append(str(e[edge]))
    bridges = [list(ab) for i, ab in enumerate(chart.seams) if k[i, i] == 0]
    assert [0, 16] in bridges and [12, 16] in bridges
    return dict(
        level1=record,
        train=train,
        held=held,
        oriented_seams=[list(map(int, e)) for e in chart.seams],
        response_columns=[
            [[i, str(a)] for i, a in enumerate(col) if a] for col in y.T.tolist()
        ],
        kernel_sha256=sha256(str(k.tolist()).encode()).hexdigest(),
        nonzero_entries=sum(1 for i in k if i),
        zero_diagonal=bridges,
        missing_column=train[-1],
        source_face=int(f),
        home_seam=list(map(int, chart.seams[edge])),
        home=series,
        held_ticks=[2, 16],
        exact_predictions=(len(held) + 15) * n,
    )


if __name__ == "__main__":
    cli(read, __file__)
