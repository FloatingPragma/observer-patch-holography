"""Check both lower-bound certificates, their realizations and the port ambiguity."""
from fractions import Fraction as F
from itertools import combinations
import json
from pathlib import Path

import numpy as np
import pytest

from ... import network
from . import clock, embedding, incidence, ranges


CHARTS = [json.loads(row)["chart"] for row in
          Path(__file__).with_name("results.jsonl").read_text().splitlines()]


@pytest.mark.parametrize("chart", CHARTS, ids=["twenty", "eighty"])
def test_all_distances(chart):
    checked, lo, hi = ranges.verify(chart)
    n = len(chart)
    lower = F("1.78411044" if n == 20 else "1.91990838")
    assert lower < lo < hi < lower+F("0.00000001")
    assert checked == {20: 150, 80: 3000}[n]
    x, directions = embedding.coordinates(chart)
    logs, other = incidence.antipodes(chart)
    assert np.allclose(x[other], -x, atol=1e-10)
    assert np.linalg.matrix_rank(x) == 3
    assert np.allclose(np.linalg.norm(directions, axis=1), 1)
    quotients = [np.linalg.norm(x[i]-x[j])/k
                 for i, log in enumerate(logs) for k, row in enumerate(log) if k
                 for j in row if i < j]
    assert len(quotients) == n*(n-1)//2
    assert abs(max(quotients)-1) < 1e-9
    assert abs(1/min(quotients)-float(lo)) < 1e-9


def test_all_port_matches_and_refinement():
    target = np.array([[(2 if i == j else -2 if i == network.opp[j]
                         else network.side(i, j)) for i in range(12)] for j in range(12)])
    charts = []
    for chart in CHARTS:
        e, _, _ = incidence.contacts(chart)
        u, v, _ = incidence.directions(e)
        source = 2*u+v
        names = list(embedding.matches(source, target))
        assert len(set(names)) == 120
        assert {p[0] for p in names} == set(range(12))
        charts.append((e, source))
    (small, gs), (large, gl) = charts
    # Compare every triple by membership, without using the substrate numbering.
    signatures = {tuple(row) for row in small}
    names = list(embedding.matches(gs, gl))
    assert len(names) == 120
    for p in names:
        assert {tuple(row) for row in large[:, p]} == signatures


def test_clock_to_range():
    (_, k0, K0), (_, k1, K1) = map(ranges.verify, CHARTS)
    # K=L/(2R). For constant area the chord ratio is 2*a/R.
    assert F("2.04439") < 11*k0/(5*K1) < 11*K0/(5*k1) < F("2.04440")
    assert F("0.97828") < 10*k1/(11*K0) < 10*K1/(11*k0) < F("0.97829")
    for chart in CHARTS:
        # Distinct constant costs in each direction. All two-hop routes
        # are faster than three contacts. Test the local obstruction.
        costs = {(i, j): 100+(7*i+11*j) % 17 for i, row in enumerate(chart) for j in row}
        times = clock.prompt(chart, costs, [0]*len(chart))
        round_trip = np.array(times) + np.array(times).T
        for h, row in enumerate(chart):
            for i, j in combinations(row, 2):
                assert round_trip[i, j] == round_trip[i, h]+round_trip[h, j]


def test_label_independence():
    for chart in CHARTS:
        n = len(chart)
        renamed = [[n-1-j for j in row[::-1]] for row in chart[::-1]]
        assert ranges.verify(renamed) == ranges.verify(chart)
        x, _ = embedding.coordinates(chart)
        y, _ = embedding.coordinates(renamed)
        assert np.allclose(x @ x.T, y[::-1] @ y[::-1].T, atol=1e-9)
