"""Source selection, material protection and independent phase controls."""

from collections import defaultdict
from itertools import product

import numpy as np
import pytest
from scipy.sparse.csgraph import connected_components, shortest_path

from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS, swap_term
from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import (
    fork, pair_radiation, pair_scale as scale, pair_source as s,
)


def test_all_shortest_charged_columns():
    w, graph = s.wiring()
    with np.load(fork.JOURNAL, allow_pickle=False) as journal:
        f, r = journal["electric"], journal["primary_rows"]
        i, slot = np.where(((r[:, 4:7] >> 4) == 1) & (r[:, :1] == 0))
        charged = f[i, 6] == -3
        j = w["peers"][i, slot]
        assert len(i) == 218 and np.all(r[j, 0] == 2)
    for a, x, y, b in s.CASES:
        da, db = shortest_path(graph, indices=[a, b], unweighted=True)
        choices = [(da[u]+db[v]+1, abs(da[u]-db[v]), u, v)
                   for u, v in zip(i[charged], j[charged], strict=True)]
        assert min(choices)[2:] == (x, y)
        assert np.isfinite(da).sum() == 5113


@pytest.mark.parametrize("case,cut,work", tuple(zip(
    s.CASES, (74, 75, 74), (6.60257108348, 8.51101714130, 11.07505374332), strict=True)))
def test_domains_and_individual_writes(case, cut, work):
    _, graph = s.wiring()
    mask = s.partition(case)
    active = graph.getnnz(axis=1) > 0
    assert graph[mask][:, ~mask].nnz == cut
    for side in (active & mask, active & ~mask):
        assert connected_components(graph[side][:, side], return_labels=False) == 1
    for charged in (True, False):
        # Apply the material permutation afresh in the two disjoint domains.
        initial = np.where(mask, 0, 6)
        stocks = initial.copy()
        settled = set()
        for t, row in enumerate(s.drive(case, charged)):
            prior = stocks.copy()
            assert len({k for i, j, _ in row for k in (i, j)}) == 2*len(row)
            for i, j, d in row:
                assert (i, j) not in settled and graph[i, j]
                settled.add((i, j))
                if not t:
                    assert (stocks[i], stocks[j]) == (0, 6)
                    stocks[i], stocks[j] = (5, 4) if charged else (4, 5)
                else:
                    assert mask[i] == mask[j]
                    stocks[i], stocks[j] = stocks[j], stocks[i]
                assert CHARGE_THIRDS[stocks[i]]-CHARGE_THIRDS[prior[i]] == d
                assert CHARGE_THIRDS[stocks[j]]-CHARGE_THIRDS[prior[j]] == -d
        assert set(np.flatnonzero(stocks != initial)) == {case[0], case[-1]}
        field = pair_radiation.response(case, charged)
        assert field.work == pytest.approx(work*charged, abs=1e-10)


@pytest.mark.parametrize("case", s.CASES)
def test_odd_exits_and_even_control(case):
    _, graph = s.wiring()
    for charged, odd in product((False, True), repeat=2):
        terms = defaultdict(int)
        for ia, ib in product(range(2), repeat=2):
            tips = (s.TIPS[case[0]][ia], s.TIPS[case[-1]][ib])
            sign = (-1)**(odd*(ia+ib))
            # The key includes the two remaining bridge flux changes.
            charge = 3*int(charged)
            key = (*tips, -charge, charge)
            for side, (tip, centre) in enumerate(zip(tips, case[::3], strict=True)):
                assert graph[tip].indices.tolist() == [centre]
                stock = (5, 4)[side] if charged else (4, 5)[side]
                hop = swap_term(stock, side*6, key[side+2])
                assert (hop.left, hop.right, hop.flux) == (side*6, stock, 0)
                final = list(key)
                final[side], final[side+2] = centre, hop.flux
                terms[tuple(final)] -= sign
        assert sum(v*v for v in terms.values()) == (0 if odd else 16)


def test_three_separations_and_unobserved_offsets():
    rng = np.random.default_rng(411)
    for case in s.CASES:
        field = pair_radiation.response(case)
        lo, hi = scale.connector(case)
        assert lo < field.gradient < hi and hi-lo < 5e-11
        controls = scale.raw_comparison(field, field.work, sum(map(len, s.drive(case))), rng)
        for panel in controls["readings"]:
            release = panel["release"]
            _, raw = scale.hands(field, True, 1., release)
            np.testing.assert_allclose(raw[1], np.exp(-1j*(field.work+.75*sum(release))/3)
                                       * abs(raw[1]), atol=1e-11, rtol=0)
            assert np.ptp(panel["interval"]) < .09
        for charged, gain in product((True, False), (1., .5)):
            light = pair_radiation.response(case, charged)
            record = scale.threshold(light, charged, gain, rng)
            base = gain/2+charged/4
            for offset in (0., .125, -.2):
                assigned = (base+offset, base-offset)
                assert light.gradient+sum(assigned) == pytest.approx(record["prediction"])
            assert np.ptp(record["interval"]) < .0008


def test_independent_detector_failures():
    middle = scale.SHOTS//2
    for invalid in ([middle, middle], [0, middle], [-1, 0], [1]):
        with pytest.raises(ValueError):
            scale.one_step(invalid, 0., 0.)
    field = pair_radiation.response(s.CASES[0])
    _, raw = scale.hands(field, True, 1., (True, True))
    data = np.rint(scale.SHOTS*(1+np.array([raw[1].real, raw[1].imag]))/2)
    # Discarding the radiation work gives a different reading.
    low, _ = scale.one_step(data, field.gradient, 0.)
    assert low > 6.
