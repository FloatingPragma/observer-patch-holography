"""Direct reciprocal detector on all full words and a second angular copy."""

from functools import cache
from math import cos, log, sqrt

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import (
    weak_angular as angular, weak_coincidence as q,
)

w, z = q.w, q.z


@cache
def apparatus():
    # Physical symbols V, U, L, D for the angular inventory's labels 0,1,2,3.
    words = np.array([0, 4, 5, 6])[angular.inventory()]
    assert words.shape == (83160, 12)
    flags = np.zeros((7, 2))
    for label in (0, 4, 5, 6):
        for event in z.repair_terms(label, 0, -6):
            bit = int(z.CHARGE_THIRDS[event.right] == -3)
            assert event.flux == -6+3*bit
            flags[label, bit] += float(event.amplitude)**2
    table = np.zeros((4, len(words)))
    # Physically rotate the inventory onto the two fixed gateway slots.
    for turn in w.ob.marker.geometry()[1][::2]:
        a, b = words[:, np.argsort(turn)[[2, 8]]].T
        for n in range(4):
            table[n] += flags[a, n//2]*flags[b, n%2]
    return words, table/60


def test_strict_seams_and_complete_assignments():
    assert q.stage() == [(1553752996, 1, 7), (1553752667, 10, 9)]
    assert {f for row, f, _ in z.services() if row == z.KEPT} == {(-6, -6, -9)}
    words, table = apparatus()
    np.testing.assert_allclose(table.sum(axis=0), 1, atol=1e-14)
    # Check all signs for every triple with its 126 spectator fillings.
    assert np.all((words == 6).sum(axis=1) == 5)
    prob = (15+q.certificate())/432
    expect = np.array([1-10/24+prob, 5/24-prob, 5/24-prob, prob])
    np.testing.assert_allclose(table.reshape(4, 660, 126).mean(axis=2), expect,
                               rtol=0, atol=2e-15)
    for name in ("prepared", "direct"):
        for index in (0, 1, None):
            _, pair = q.bank(name, index)
            for t in (0., .25):
                evolved = w.dwell(t)@pair
                probabilities = np.repeat(abs(w.chamber()[2]@evolved)**2/(66*126), 126)
                np.testing.assert_allclose(table@probabilities, q.distribution(evolved),
                                           rtol=0, atol=1e-13)


def test_second_lowest_copy_and_lost_phase():
    words, table = apparatus()
    # Alternative orthogonal copy from test_weak_angular, at the same price.
    h, c, transform = w.chamber()
    u = c@transform[w.WORDS.index((8, 0, 2))]
    parts = np.column_stack((u, 10*u-h@u))
    mat = np.zeros((12, 12, 2), dtype=np.int64)
    for value, (x, y) in zip(parts, w.PAIRS, strict=True):
        mat[x, y] = mat[y, x] = value
    i = np.nonzero(words == 4)[1]
    j, k = np.nonzero(words == 5)[1].reshape(-1, 2).T
    ds = np.nonzero(words == 6)[1].reshape(-1, 5).T
    first = 2*mat[j, k]-mat[i, j]-mat[i, k]
    other = 9*sum(2*mat[i, d]-mat[j, d]-mat[k, d] for d in ds)-5*first
    assert not other.reshape(660, 126, 2).sum(axis=1).any()
    # Apply the original 30 contacts to each full column.
    cols = np.column_stack([first, other])
    action = np.zeros_like(cols)
    key = 7**np.arange(12, dtype=np.int64)
    keys = words@key
    order = np.argsort(keys)
    diagonal = np.zeros(len(words))
    for a, b in angular.CELL_SEAMS:
        target = keys+(words[:, b]-words[:, a])*(key[a]-key[b])
        moved = order[np.searchsorted(keys[order], target)]
        action += cols-cols[moved]
        diagonal += (words[:, a] != words[:, b])/2
    np.testing.assert_array_equal(action, 10*cols-cols[:, [1, 0, 3, 2]]*[1, 10, 1, 10])
    first, other = (v@[1., 1/sqrt(10)] for v in (first, other))
    assert abs(np.average(table[3], weights=other**2)-.03614318597) < 1.e-10
    # Recording every placement preserves all charge flags and loses stationarity.
    prob = first**2/(first@first)
    np.testing.assert_allclose(table@prob, q.distribution(q.bank("direct", 0)[1]),
                               atol=1.e-13, rtol=0)
    assert diagonal@prob > 10


def test_coherent_term_and_entropy():
    h, _, transform = w.chamber()
    ok, raw = q.bank("direct", None)
    assert abs(ok-3/176/110) < 1.e-14
    assert abs(raw@h@raw/2-6.5) < 1.e-13
    for t in (0., .23, .42, 1., 1.53):
        joint = q.distribution(w.dwell(t)@raw)[3]
        assert abs(joint-(3679+11*cos(sqrt(10)*t))/95040) < 1.e-14
    # The normalized off-diagonal term can attain its operator bound.
    lo, hi = [q.bank("direct", j)[1] for j in (0, 1)]
    balanced = (lo+hi)/sqrt(2)
    assert abs(q.energy(q.distribution(balanced)[3])-5-sqrt(1210)/46) < 1.e-12
    assert abs((transform@balanced)@(transform@balanced)-66) < 1.e-12
    endpoints = [q.distribution(v) for v in (lo, hi)]
    middle = np.mean(endpoints, axis=0)
    for sign, law in zip((-1, 1), endpoints, strict=True):
        assert abs(law[3]-(3610+sign*23*sqrt(10))/95040) < 1.e-14
        slope = -(law-middle)@np.log(middle)
        assert abs(slope-log(2621161/2131705)*sign*23*sqrt(10)/95040) < 1.e-14


def test_counts_and_held_out_reading():
    data = q.run()
    for key, row in data["selected"].items():
        target = 5+(1 if key == "high" else -1)*sqrt(10)/2
        assert sum(row["counts"]) == q.TRIALS
        assert row["counts"][0] > 0
        for label in ("price", "clock"):
            assert row[label][0] < target < row[label][1]
        for label in ("first", "second"):
            assert row[label][0] < 5/24 < row[label][1]
    assert data["selected"]["low"]["joint"][1] < data["selected"]["high"]["joint"][0]
    for key, gain in (("coherent", 1.), ("half", .5)):
        panel = data[key]
        for label, x in (("gap", gain*sqrt(10)), ("exposure_work", 6.5*gain),
                         ("uncorrected", 155/23)):
            assert panel[label][0] < x < panel[label][1]
        assert q.overlap(panel["sixth"], panel["measured_sixth"])
    counts = data["coherent"]["counts"].copy()
    counts[6] = counts[0]
    with pytest.raises(ValueError, match="Held-out"):
        q.decode(counts, data["tick"])
    with pytest.raises(ValueError, match="contrast"):
        q.decode(dict.fromkeys(q.STEPS, counts[0]), data["tick"])
    with pytest.raises(ValueError, match="Incomplete"):
        q.interval([q.TRIALS, 0, 0, 0, 0])
