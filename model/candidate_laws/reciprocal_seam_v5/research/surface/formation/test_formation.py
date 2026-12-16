"""Check the launch, receiver inversion, paid flight and the deposited controls."""

from fractions import Fraction
from itertools import permutations

import networkx as nx
import numpy as np
import pytest

from .. import leaves, tomography
from . import guide, shorten, source, terminal, trails, work


def test_all_priorities_and_cuts():
    # Two opposed forks. Every edge has the same chance although inputs differ.
    tree = [(0, 1), (0, 2), (0, 3), (3, 4), (3, 5)]
    for edges in permutations(tree):
        direct = source.meet(edges)
        reverse = source.meet(edges[::-1])
        for k, (a, b) in enumerate(edges):
            weight = sum(p for j, p in direct.values() if j == k)
            assert weight == 2
            g = nx.Graph(tree)
            assert direct[a, b][1]*reverse[a, b][1] == Fraction(1, 2**(g.degree(a)+g.degree(b)-2))


@pytest.mark.parametrize("level", [1, 2, 3, 4])
def test_order_independence_on_the_reserved_input_law(level):
    edges = tomography.ballots(level)
    for order in (edges, edges[::-1]):
        trial = source.primary(order)
        n = len(trial.sector.owners)
        assert trial.success == pytest.approx(2/n, abs=1e-14)
        assert set(trial.weights.values()) == {Fraction(2, n*(n-1))}
        a = nx.to_numpy_array(nx.Graph(list(order)), nodelist=trial.sector.owners)
        laplacian = np.diag(a.sum(axis=1))-a
        assert np.max(abs(trial.density-laplacian/(n*(n-1)))) < 1e-14
        assert np.linalg.norm(trial.density @ np.ones(n)) < 1e-14
        assert trial.tapes == 2*trial.allowed
        assert abs(trial.before+trial.failed_change+trial.successful_change
                   -trial.failed_field-trial.successful_field) < 1e-12
        assert abs(trial.successful_field-trial.success*(n*trial.before/(n-1)-.25)) < 1e-12


@pytest.mark.parametrize("level", [1, 2, 3, 4])
@pytest.mark.parametrize("reverse", [False, True])
def test_one_order_predicts_the_held_bank(level, reverse):
    result = work.experiment(level, reverse)
    assert result["floor"] > .25
    live, marked = result["live"], result["marked"]
    for row in (live, marked):
        assert abs(row["rate"]-result["success"]) < leaves.RADIUS
        assert row["error"] < .000003 < row["radius"] < .00012
        assert row["miss"] < .000002 and row["transfer"] < .00002
        assert row["switch"] < .00004 and abs(row["balance"]) < .00008
        assert row["signal"] > .005
    m = len(leaves.guide(level))
    expected = 6*leaves.RATE*result["success"]*result["first"]/m
    assert abs(live["charge"]-marked["charge"]-expected) < 1e-12
    assert abs(live["net"]-marked["net"]) > .003


@pytest.mark.parametrize("level,lengths,balanced,released", [
    (1, {1: 2}, 0, 2), (2, {1: 5, 2: 4, 3: 1}, 2, 7),
    (3, {1: 38, 2: 6}, 2, 41), (4, {1: 134, 2: 44, 3: 5}, 25, 162),
])
def test_complete_production_tapes(level, lengths, balanced, released):
    result = trails.summary(level)
    assert result["lengths"] == lengths and result["balanced"] == balanced
    low, high = trails.length_bounds(f"level{level}")
    links = sum(k*v for k, v in lengths.items())
    assert low <= links <= high
    assert result["mean"] == links/4
    direct = terminal.observe(level)
    assert direct["outcomes"]["resolved"] == released
    assert direct["smallest"][0] > .0528
    extra = shorten.observe(level)
    assert sum(extra["outcomes"].values()) == sum(lengths.values())-released
    if extra["smallest"]:
        assert extra["smallest"][0] > .013
        assert extra["total_paid"] <= 0


def test_cut_includes_halo_in_path_bounds():
    assert trails.length_bounds(trails.archive.SLICE) == (14650044, 23673051)


def test_single_contact_and_orientation_price():
    p, expected = trails.fixed_pair()
    assert abs(p[0]-expected) < 1e-12
    assert p[1] == pytest.approx(.5)
    assert p[0] > .526
    # m differs from m+3 on one seam. Integer preparation gives a sharp lower bound.
    for m in range(-20, 21):
        assert m*m+(m+3)**2 >= 5
        assert (m*m+(m+3)**2 == 5) == (m in (-1, -2))


def test_ballistic_control_includes_the_background():
    data = guide.experiment()
    for (loaded, marked), r in data.items():
        assert r["error"] < leaves.RADIUS
        assert abs(r["activate"]-work.MINUS/(1+int(marked))) < 1e-11
        if loaded:
            assert r["deposit"] > 18 and r["mean"] > 30
            assert abs(r["net"]) < .001 and r["second"] > 1
        else:
            assert r["deposit"] == 0 and r["mean"] < 6
            assert abs(r["mean"]/2-r["birth"]-r["net"]) < 2e-10
    with pytest.raises(ValueError):
        guide.fourier(40)
