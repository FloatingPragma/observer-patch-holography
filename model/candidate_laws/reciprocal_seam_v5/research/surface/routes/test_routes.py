"""Check the signed chart, the finite exclusion and two extra instruments."""

from math import isclose

import numpy as np
import pytest

from . import banks, chart, lift, paired, pulse


def test_native_charts_and_exits():
    assert chart.spheres() == [(1, 120, 120), (2, 720, 240), (3, 3360, 480), (4, 14400, 960)]
    for k in range(7):
        assert chart.subdivision(k) == (4**k, 3*2**k)
    assert chart.central() == dict(calibration=3, tie=9, quiet=5, abstain=4)
    assert chart.comparison_patch() == (16608, 21670, 1177)
    with pytest.raises(ValueError):
        chart.mark(chart.C+4**chart.DEPTH)
    with pytest.raises(ValueError):
        chart.trace([(0, 3)])


def test_step_changes_and_reverse_readings():
    for k in range(1, 6):
        for i in range(4**k):
            a = chart.descend(i, k)
            assert sum(a.q) == 0 and max(a.q) < 2**k
            for s in range(3):
                out = chart.gate(i, s, k)
                if out:
                    peer, r = out
                    b = chart.descend(peer, k)
                    assert chart.counts(a, b) == chart.trace([(s, r)])[0]
                    assert chart.trace([(s, r), (r, s)]) == ((0, 0, 0), 1, 0)
                    assert chart.counts(b, a)[r] == 1


def test_held_comparison():
    _, d, n, margin = lift.panel()
    assert margin == 49152
    assert lift.hidden(d, n) == (7394, 7396, 7396)
    assert lift.report()["observed"] == 7394
    assert lift.five(d, n).shape == (8, 5)
    assert tuple(n[7]) == (1155, 3407, -4561)
    d[7, 5] = d[5, 7] = 90
    assert lift.hidden(d, n) == (7394, 7396, 7396)
    with pytest.raises(ArithmeticError):
        lift.five(d, n)
    with pytest.raises(ValueError):
        lift.exclusion(d, n[:, ::-1])


def test_power_and_direction_controls():
    control = banks.controls()
    assert control[3]["charged"] > .78 and .53 < control[-3]["charged"] < .54
    for side in control.values():
        for key in ("neutral", "marked"):
            assert isclose(side[key], .5, abs_tol=2e-14, rel_tol=0)
    with pytest.raises(ValueError):
        pulse.readout(np.ones((3, 2, 2)), [.5, .5])
    with pytest.raises(ValueError):
        pulse.partition(4, np.array([3, -4, 1]))
    with pytest.raises(ValueError):
        banks.preloads([1, 0])
    with pytest.raises(ValueError):
        pulse.invert(np.array([1, 2, 3]))


def test_timing_and_work():
    totals = pulse.report()
    assert (totals["paths"], totals["distinct"], totals["links"]) == (45, 17, 642)
    assert totals["synthetic"] == 28 and totals["reversed"] == [-1, -1, 0]
    assert totals["largest_error"] < min(totals["bars"])
    assert max(totals["bars"]) < .116 and totals["union"] < 6e-8
    assert totals["pulse_timeout"] < totals["primary_timeout"] < 2e-15


def test_unchanged_work_contrast_on_longer_path():
    a, b = list(banks.central())[:2]
    assert a[0] == b[0] == 1597150785
    short, long = a[1], b[1]
    assert long == [3, -2, 1, -3] and short == [1, -2]
    for marks in (short, long):
        assert tuple(pulse.work(marks)) == (1, -1, 0)
    assert np.all(banks.bill(long)[0]-banks.bill(short)[0] == 2)


def test_all_paired_readings_and_residuals():
    assert paired.report() == dict(
        pairs=11778, left=588, right=589, centers=1046, locations=11778, depth=(8, 56),
        contacts=(18, 124, 869414), excess=(2, 22),
        additive_error=528, settings=114, peak_supply_twice=632936, peak_transfers=13904)
    names, y, a, b, sites = paired.bookings()
    _, potential = paired.separate(names, y, a, b)
    err = potential[b]-potential[a]-y[a]*y[b]
    assert min(err) == -528 and max(err) == 528
    assert np.array_equal(sites[:, 1]-sites[:, 2], y[a])
    assert np.array_equal(sites[:, 1]+sites[:, 2], y[b])
    assert len(set(sites[:, 0])) == 29


def test_range_on_independent_contact_search():
    import networkx as nx

    keys, links, _ = chart.screen_patch.read()
    graph = nx.Graph()
    i, axis = np.where(links >= 0)
    graph.add_edges_from(zip(keys[i], keys[links[i, axis]]))
    for u, v, z, d in ((1597171731, 1597171979, 22, 46),
                       (1597150274, 1597152369, 21, 64),
                       (1597155425, 1597149569, 56, 124)):
        path = nx.shortest_path(graph, u, v)
        assert len(path) == d+1
        start, stop = map(np.array, map(chart.displacement, (u, v)))
        assert sum(abs(stop-start)) == 2*z
        assert sum(banks.offer(5, 0)[1] for _ in path[1:]) == d//2


def test_total_supply_by_independent_cut_counts():
    m = paired.CAPACITY
    for k in range(m+1):
        expected = (k*k, (m+1)*k*k+2*sum(j*j for j in range(k)), (m+k)*k)
        assert paired.meter(k) == paired.meter(-k) == expected
    with pytest.raises(ValueError):
        paired.meter(m+1)
