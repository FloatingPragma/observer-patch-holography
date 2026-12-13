from fractions import Fraction

import networkx as nx
import pytest

from .rule import repair
from .source_check import run, sphere, threshold


def test_all_strict_bridges():
    census = [run(i) for i in range(1, 5)]
    assert [(s["strict"], s["bridges"], s["component_sum"]) for s in census] == [
        (3, 4, -46),
        (20, 28, -182),
        (61, 76, -637),
        (218, 263, -2333),
    ]
    assert [len(s["strict_bridges"]) for s in census] == [0, 0, 4, 8]
    passed, failed, mixed = [], [], []
    for s in census:
        for row in s["strict_bridges"]:
            edge = s["level"], row["double"], row["vacancy"]
            outcomes = {b <= 9 for _, b in row["variants"]}
            (
                mixed if len(outcomes) == 2 else passed if True in outcomes else failed
            ).append(edge)
    assert len(passed) == 9
    assert mixed == [(3, 403, 400), (4, 3665, 3676)]
    assert failed == [(3, 1049, 726)]


def test_sharp_archive_and_fresh_charge_balance():
    graph, loads, q, strict = sphere(3, False)
    assert strict[1049, 726] == (9, -3)
    graph.remove_edge(1049, 726)
    tip = sorted(nx.node_connected_component(graph, 726))
    assert tip == [726, 727, 732]
    assert [(loads[i], q[i]) for i in tip] == [(0, 0), (1, 0), (2, -3)]
    for single, required in [(-3, 45), (0, 27), (1, 21)]:
        f = single - 3
        slack = 9 + f * f - (f - 3) ** 2
        assert slack == 9 - required < 0
        (denied,) = repair(0, 6, f, 9)
        assert not denied.admitted and denied.reserve == 9 and denied.term.flux == f
        assert {item.reserve for item in repair(0, 6, f, required)} == {0, required}


def test_cycle_and_fractional_controls():
    graph, _, _, strict = sphere(1, False)
    for double, vacancy in strict:
        graph.remove_edge(double, vacancy)
        # This return path completes a unit circulation through the removed edge.
        assert nx.has_path(graph, double, vacancy)
        graph.add_edge(double, vacancy)
    assert threshold(Fraction(-1, 2)) == 12
    with pytest.raises(TypeError):
        repair(0, 6, Fraction(-1, 2), 12)
