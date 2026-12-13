"""Transfer the address action to the Level 3 visitor and test field response rank."""

from fractions import Fraction as F
from itertools import combinations
import networkx as nx
import numpy as np
from scipy.linalg import expm

from ....reciprocal_seam.openwave.row_29.forced_step import forced_step as source
from ..free_records.box import cli
from ..scale import test_scale as bridge, test_second as visitor
from .matter import reduce_action


def responses():
    chart = source.sphere_chart(
        f"level3-seed{source.SEED}", "registered", *source.archive(3)
    )
    n = len(chart.seams)
    graph = nx.Graph(chart.seams)
    cuts = {tuple(sorted(edge)) for edge in nx.bridges(graph)}
    law = source.face_step(chart)
    links = [
        (100, 120),
        (100, 103),
        (100, 152),
        (101, 103),
        (102, 103),
        (101, 109),
        (101, 122),
    ]
    indices = [chart.index[e] for e in links]
    assert (
        [e in cuts for e in links]
        == [chart.bridge(i) for i in indices]
        == [True] * 3 + [False] * 4
    )

    def pulse(j):
        start = [F(int(i == j)) for i in range(n)]
        end, _ = source.advance(law, start, [F(0)] * chart.faces)
        assert chart.divergence(start) == chart.divergence(end)
        return tuple(a - b for a, b in zip(start, end, strict=True))

    first, second = pulse(indices[3]), pulse(indices[5])
    block = [first[indices[3]], first[indices[5]], second[indices[5]]]
    a, b, c = block
    assert a * c - b * b == F(1, 135)
    # The other edge at 103 is opposite. At 101 all three arrows point out.
    held = [
        tuple(-v for v in first),
        tuple(-x - y for x, y in zip(first, second, strict=True)),
    ]
    assert held == [pulse(indices[j]) for j in (4, 6)]
    cols = [pulse(j) for j in indices[:3]] + [first, held[0], second, held[1]]
    assert not any(any(row) for row in cols[:3])
    assert all(
        col[j] == cols[i][k]
        for i, j in enumerate(indices)
        for k, col in zip(indices, cols, strict=True)
    )
    # Independent form from the signed face incidence.
    for j, col in zip(indices, cols, strict=True):
        assert all(
            col[i]
            == sum(
                row.get(j, 0) * term.get(i, 0) for row, term in zip(*law, strict=True)
            )
            for i in indices
        )
    return dict(
        seams=n,
        links=[list(e) for e in links],
        indices=indices,
        signed_faces=[[[int(f), int(t)] for f, t in chart.sides[i]] for i in indices],
        responses=[[str(col[j]) for col in cols] for j in indices],
        rank=2,
        independent_minor=str(a * c - b * b),
        held_entries=2 * n,
    )


def period(y, idle=True):
    # SITES order becomes 103,100,120. Reverse the second link's orientation.
    h, k = reduce_action(1, 5, 4, (0, 3 - y), idle=idle)
    order = [1, 2, 0]
    return (expm(-1j * k) @ expm(-1j * h))[np.ix_(order, order)]


def gaps(u):
    w = np.linalg.eigvals(u)
    return np.sort([abs(np.angle(a / b)) for a, b in combinations(w, 2)])


def read(mounted=False):
    frequencies, one, flat, _ = visitor.run(mounted)
    u, v = [period(y) for y in (0, 1)]
    for y, p in enumerate((u, v)):
        np.testing.assert_allclose(p, visitor._period(y), atol=1e-14, rtol=0)
    np.testing.assert_allclose(gaps(v), frequencies, atol=1e-11, rtol=0)
    # Stationary unmarked source. Predict all visitor gains using the action alone.
    prep = np.array([1, 0, -1]) / np.sqrt(2)
    weights = visitor._packet(gaps(u))
    series = [np.linalg.matrix_power(u, j) @ prep for j in range(len(weights))]
    rho = sum(t * np.outer(z, z.conj()) for t, z in zip(weights, series, strict=True))
    gains = []
    for j in range(13):
        readout = np.linalg.matrix_power(v, j)[2]
        gains.append(float(1 + 3 * (readout @ rho @ readout.conj() - rho[2, 2]).real))
    predicted = np.correlate(gains, visitor._packet(gaps(v)))
    np.testing.assert_allclose(predicted, flat, atol=1e-11, rtol=0)
    np.testing.assert_allclose(
        np.correlate(gains, visitor._packet(gaps(v)[[0, 2]]))[:3],
        one,
        atol=1e-11,
        rtol=0,
    )
    parked = gaps(period(1, False))
    assert np.max(abs(parked - frequencies)) > 0.001
    return dict(
        level3=bridge.pilot.HASH,
        archive=bridge.SPHERE,
        field=responses(),
        lines=gaps(v).tolist(),
        no_idle_lines=parked.tolist(),
        gains=gains,
        one_line=one.tolist(),
        cancelled=predicted.tolist(),
    )


if __name__ == "__main__":
    cli(read, __file__)
