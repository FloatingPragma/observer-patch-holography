"""Check the surface inference against independent momentum and Fock calculations."""

from itertools import permutations

import numpy as np
import pytest
from flint import arb

from .. import geometry, release
from . import box, gate, plane, ring


def inside(interval, expected):
    return interval[0] <= expected <= interval[1]


def test_both_calibrations_and_all_reserved_shapes():
    for home in geometry.HOMES:
        for stream in (46, 47, 48):
            _, price, _ = release.calibrate(home, stream)
            assert inside(9*price, plane.KAPPA)
            assert max(abs(9*price-plane.KAPPA)) < float(box.PRICE_PAD)
    for shape in plane.BOXES:
        observation = plane.experiment(shape)
        for record in observation["readers"].values():
            assert record["aligned"]
            assert inside(record["linear"], observation["direct"])
            assert inside(record["work"], observation["cost"])


def test_separate_probes_miss_an_incompatible_joint_cost():
    shape = (7, 7, 7)
    a = plane.return_map(shape, plane.successor(7))
    b = plane.return_map(shape, plane.successor(7, 2))
    assert np.max(abs(a-b)) < 1e-11
    wrong = plane.experiment(shape, 2)
    assert abs(wrong["direct"]-plane.KAPPA*plane.bulk(shape)) > .0006
    for report in wrong["readers"].values():
        assert not report["aligned"] and report["linear"] is None
        assert report["seen"][0] > report["work"][1]
    with pytest.raises(ValueError):
        plane.return_map((3, 3, 6), plane.successor(6, 2))


def test_every_five_cycle_against_a_direct_gauss_solve():
    n = 5
    shape = (1, 1, n)
    reference = plane.return_map(shape, plane.successor(n))
    gram = ring.field(n)
    matches = 0
    for tail in permutations(range(1, n)):
        order = np.array([0, *tail])
        cycle = np.empty(n, int)
        cycle[order] = np.roll(order, -1)
        data = plane.return_map(shape, cycle)
        assert np.allclose(data, reference, atol=1e-12, rtol=0)
        charge = np.eye(n)-np.eye(n)[cycle]
        paid = plane.KAPPA*np.trace(charge @ gram @ charge.T)/n
        assert abs(plane.joint_work(data[0, 1], cycle)-paid) < 1e-12
        if abs(paid-2*plane.KAPPA*(gram[0, 0]-gram[0, 1])) < 1e-10:
            matches += 1
            assert np.all(cycle == plane.successor(n)) or np.all(cycle == plane.successor(n, -1))
    assert matches == 2


@pytest.mark.parametrize("side,lo,hi,spacing,weight", (
    (3, ".01840", ".02359", ".03680", ".9933"),
    (4, ".01686", ".02832", ".03373", ".9761"),
    (5, ".01211", ".03850", ".02424", ".8996"),
))
def test_full_finite_box(side, lo, hi, spacing, weight):
    shape = (side,)*3
    proof = box.bounds(shape)
    assert proof["gap_low"] > arb(lo) and proof["gap_high"] < arb(hi)
    assert proof["weight"] > arb(weight) and proof["spacing"] > arb(spacing)
    window = gate.instrument(shape, proof)
    assert window["correct_min"] > arb(".179")
    assert window["wrong_max"] < arb(".0011")
    assert window["guard_bins"] == 500
    assert proof["correction"] < proof["coarse"]
    assert abs(float(proof["linear"])-plane.KAPPA*plane.bulk(shape)) < 1e-10
    if side == 5:
        assert proof["coarse"] > proof["linear"]


def test_lost_bound_is_inconclusive():
    proof = box.bounds((6,)*3)
    assert proof["ceiling"] > proof["free_min"]
    assert proof["weight"] is None and "gap_low" not in proof
    with pytest.raises(ValueError):
        gate.instrument((6,)*3, proof)


@pytest.mark.parametrize("n,expected", ((4, .0128448399622), (3, .0106813223522)))
def test_full_depth_ring_and_surface_transfers(n, expected):
    predicted = box.bounds((1, 1, n))
    exact = ring.solve(n)
    zero = ring.solve(n, fraction=0.)
    small = ring.solve(n, fraction=.001)
    reverse = ring.solve(n, even=-1)
    measured = ring.readings(n, exact)
    assert abs(float(predicted["neutral_trial"])-plane.KAPPA*ring.projection(n, 0, 1)) < 1e-11
    assert exact["spin_gap"] > float(predicted["spacing"])
    for q in (1, -1):
        gap = exact["gap"][q]
        assert abs(gap-expected) < 1e-10
        assert abs(zero["gap"][q]) < 1e-11
        assert abs(reverse["gap"][q]-gap) < 1e-11
        assert float(predicted["gap_low"]) < gap < float(predicted["gap_high"])
        assert exact["levels"][q][1]-gap > float(predicted["spacing"])
        slope = plane.KAPPA*(ring.projection(n, q, 1)-ring.projection(n, 0, 1))
        assert abs(slope-float(predicted["linear"])) < 1e-11
        assert abs(1000*small["gap"][q]-slope) < 2e-8
        assert 0 < gap-exact["field"][q] < 1e-5
        for rail, port in enumerate(exact["ports"][q]):
            mirror = reverse["ports"][q][1-rail]
            transfer = port["weights"]
            assert np.allclose(mirror["weights"], transfer, atol=1e-11, rtol=0)
            assert abs(sum(transfer)-1) < 1e-12
            assert port["blocked_work"] > .09
            assert port["controller_work"] > port["transfer_work"] > gap
            if rail == int(q < 0):
                assert float(predicted["weight"]) < n*transfer[0] < 1
            else:
                assert transfer[0] < 1e-20
            for record in measured.values():
                item = record["reports"][q]
                assert inside(item["work"], gap) and record["linear"][0] > item["work"][1]
                for bounds, actual in zip(item["bins"][rail], transfer, strict=True):
                    assert inside(bounds, actual)


def test_odd_current_has_no_linear_gap_on_odd_ring():
    assert plane.bulk((1, 1, 3), even=0) == 0
    actual = ring.solve(3, even=0)
    assert 0 < max(actual["gap"].values()) < 2e-6
    with pytest.raises(ValueError):
        plane.bulk((1, 1, 4), even=0)


def test_fermion_anticommutator_on_different_and_identical_slots():
    for i in range(6):
        for j in range(6):
            add_i = ring.add(6, 2, i)
            add_j = ring.add(6, 2, j)
            anti = add_i @ add_j.T + ring.add(6, 3, j).T @ ring.add(6, 3, i)
            assert np.array_equal(anti.toarray(), np.eye(20)*(i == j))
