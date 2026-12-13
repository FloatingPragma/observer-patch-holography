"""Independent checks of interval coverage, local records and matched transfer stamps."""

from itertools import product
import json
from math import cos, pi

from scipy.stats import binomtest

from model.candidate_laws.reciprocal_seam.openwave.row_02.enclosure.residence import (
    measure as m,
)

R = json.loads(m.OUT.read_text())


def test_hand_and_coverage():
    source = R["source"]
    assert m.run(source) == R
    owners = source["owners"]
    for x, counts in [(m.J, (97, 181, 2)), (m.P, (98, 182, 0)), (m.H, (98, 182, 6))]:
        row = owners[str(x)]
        assert (row["raw"], row["returned"], row["hand"]) == counts
    assert owners[str(m.A)]["hand"] == 255
    for (n, *hits), bounds in zip(
        source["chart_30_counts"], R["chart_30_intervals"], strict=True
    ):
        for k, (a, b) in zip(hits, bounds, strict=True):
            lower, upper = binomtest(k, n).proportion_ci(confidence_level=1 - 0.01 / 12)
            assert max(abs(a - lower), abs(b - upper)) < 1e-8


def test_record_orders_and_exposures():
    # Enumerate all split and reunion times up to each of the shorter seals.
    assert R["seal_counts_A_H"] == [[5, 6], [4, 5]]
    for a, h in R["seal_counts_A_H"]:
        for start, stop in product(range(a + 1), repeat=2):
            if start > stop:
                continue
            for wait_a, wait_h in [(0, 0), (1, 0), (0, 1)]:
                continuous = 2 * (start + stop - start + wait_a)
                split = 2 * start + (stop - start + wait_a) + (stop - start + wait_h)
                assert split - continuous == wait_h - wait_a
    for op, i, j, a, b, *_ in m.pair.native.columns():
        n = m.pair.native.N
        assert n[i] + n[j] == n[a] + n[b]
        if {i, j} == {0, 6} and op == "repair":
            assert n[a] == n[b] == 1
    for name, coef in [("matched", 0), ("extra_H", 1), ("extra_A", -1)]:
        for value, sign in zip(R["split_sensitivity"][name], (1, -1), strict=True):
            assert abs(value - cos(coef / 36 + sign * pi / 6) / 2) < 1e-12
    assert R["split_sensitivity"]["grant_disclosed"] == [0, 0]
