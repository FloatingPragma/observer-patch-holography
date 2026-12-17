"""Independent enumeration and native controls for an equal-charge tag."""

import json
from collections import Counter
from fractions import Fraction
from itertools import permutations

import networkx as nx
import numpy as np
import pytest

from ... import dynamics as v5
from . import trees as tr


def test_all_induced_without_label_or_response_selection():
    receipt = tr.report()
    assert receipt == json.loads(tr.OUT.read_text())
    _, sites, edges = tr.panel()
    # Grow through mutual edges only, stopping at a chord.
    g = nx.Graph(edges)
    sets = {frozenset((v,)) for v in sites}
    counts = Counter()
    while sets:
        new = set()
        for group in sets:
            for x in {j for i in group for j in g[i]} - group:
                if sum(k in group for k in g[x]) == 1:
                    new.add(group | {x})
        counts.update(str(len(group)) for group in new)
        sets = new
    assert dict(counts) == receipt["induced_by_size"]
    assert sum(counts.values()) == 1202 and receipt["branched"] == 984
    assert receipt["launches"] == 10014
    assert receipt["first_home_difference"] == {"2": 7919, "3": 1680, "4": 415}
    assert receipt["least_best_home"] == "1/64"
    assert receipt["least_best_over_receivers_by_three"] == "1/16"


def native(edges, j, tag, field):
    word = [2] * (len(edges) + 1)
    word[j] = tag
    start = v5.primary(word, edges, field)
    [(observed, weight)] = start.items()
    assert observed[:2] == (tuple(word), tuple(field)) and weight == 1
    period = len(v5.Sector(edges, dict(enumerate(word)), field).layers)
    return start, period


def probs(state, tag):
    values = v5.distribution(state)
    assert all(w.count(tag) == 1 for w, _ in values)
    return np.array(
        [
            sum(p for (w, _), p in values.items() if w[j] == tag)
            for j in range(len(values))
        ]
    )


@pytest.mark.parametrize("tag", [1, 3])
def test_tight_home_control_on_actual_six_home_panel(tag):
    tight = json.loads(tr.OUT.read_text())["worst_case"]
    _, _, all_edges = tr.panel()
    sites = tight["panel"]
    edges = [
        (sites.index(a), sites.index(b))
        for a, b in all_edges
        if a in sites and b in sites
    ]
    launch = sites.index(tight["launch"])
    initial, n = native(edges, launch, tag, [1, -2, 3, 0, 1])
    assert n == 3
    a = v5.release(initial, edges, n)
    b = {(w, f, tape + (w,)): weight for (w, f, tape), weight in a.items()}
    np.testing.assert_allclose(probs(a, tag), probs(b, tag), atol=2e-14)
    for turn in range(2, 5):
        free = v5.release(initial, edges, turn * n)
        copied = v5.release(b, edges, (turn - 1) * n)
        assert all(f == (1, -2, 3, 0, 1) for _, f, _ in free)
        got = (probs(free, tag) - probs(copied, tag))[launch]
        assert got == pytest.approx([0, 0, -1 / 64][turn - 2], abs=2e-13)


def test_star_is_not_a_four_home_line():
    for order in permutations((1, 2, 3)):
        edges = [(0, j) for j in order]
        n, x, y = tr.period(edges)
        assert complex(np.trace(x), np.trace(y)) / (1 << n) == (5 - 7j) / 4
        for launch in range(4):
            state, period = native(edges, launch, 1, [0] * 3)
            result = probs(v5.release(state, edges, 12 * period), 1)
            expected = (
                Fraction(3213233141, 17179869184)
                if launch
                else Fraction(6033928685, 68719476736)
            )
            assert result[launch] == pytest.approx(float(expected), abs=2e-13)


def test_two_stops_spread_bound_tight_on_pair():
    u = np.array([[1 - 1j, 1 + 1j], [1 + 1j, 1 - 1j]]) / 2
    x = np.array([np.cos(np.pi / 8), -1j * np.sin(np.pi / 8)])
    for a in (x, u @ x):
        assert 1 - sum(abs(a) ** 4) == pytest.approx(0.25)
