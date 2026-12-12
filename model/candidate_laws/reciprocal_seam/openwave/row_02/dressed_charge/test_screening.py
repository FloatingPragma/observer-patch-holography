"""Witnesses for static screening and the five-bond release."""

from fractions import Fraction as F
from itertools import combinations, permutations

import numpy as np
import pytest
from scipy.sparse.csgraph import shortest_path

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import band, screening
from model.candidate_laws.reciprocal_seam.openwave.row_31.loop_phase import loop_phase


def test_honeycomb_cut_sizes():
    d, _ = band.chart(36, 36, primitive=True)
    graph = abs(d) @ abs(d.T)
    radius = shortest_path(graph, indices=0, directed=False, unweighted=True)
    for r in range(24):
        sizes = np.count_nonzero(radius == r)
        assert sizes == (1 if r == 0 else 3*r)
        boundary = d.T @ (radius <= r).astype(int)
        assert abs(boundary).sum() == 9 * (r // 2) + (3 if r % 2 == 0 else 6)


def test_deposited_spheres():
    for level, (r, value) in enumerate((
        (10, 0.520224085), (22, 0.735692794),
        (44, 0.766326356), (91, 0.926581150),
    ), start=1):
        row = screening.survey(level)
        assert row["radius"] == r
        assert row["sites"][:3] == (10, 13, 11)
        lo, hi = row["far"]
        assert screening.STAR < row["lower"] <= lo <= hi
        assert hi - lo < F(1, 10**8)
        assert abs(float(lo) - value) < 1e-9


def test_minima_on_all_six_site_orderings():
    _, edges, sites = screening.enrolled(1)
    _, gradient, _ = loop_phase.level1_chart().matrices()
    inverse = np.linalg.pinv(gradient.T)
    stars = []
    for word in set(permutations(screening.START)):
        e = inverse[:, sites] @ [screening.CHARGE_THIRDS[i] for i in word]
        energy = e @ e / 36
        if abs(energy - float(screening.STAR)) < 1e-12:
            stars.append(word)
        else:
            assert energy >= float(screening.STAR + screening.GAP) - 1e-12
    outgoing = set(screening.TARGETS)
    assert len(stars) == 12 and outgoing < set(stars)
    assert {word for word in stars if word[1] == 5} == outgoing
    lo, hi = screening.resistance_interval(edges, [10, 13, 11, 36])
    assert lo <= screening.STAR <= hi


def test_two_negative_cut_projections_and_misplaced_returns():
    _, gradient, _ = loop_phase.level1_chart().matrices()
    common = np.linalg.pinv(gradient.T)
    pairs = list(combinations(range(gradient.shape[1]), 2))
    negative = np.zeros((len(pairs), gradient.shape[1]))
    negative[np.arange(len(pairs))[:, None], np.array(pairs)] = 1
    boundary = negative @ gradient.T
    size = (boundary**2).sum(axis=1)
    neighbours = (boundary @ gradient < 0)
    # Fill all distinct external neighbours first, then the lowest available sites.
    order = np.argsort(negative - neighbours, axis=1, kind="stable")
    charges = -3*negative
    charges[np.arange(len(pairs))[:, None], order[:, :6]] = 1
    field = charges @ common.T
    np.testing.assert_allclose(field @ gradient, charges, atol=1e-12)
    parallel = -6*boundary/size[:, None]
    np.testing.assert_allclose((parallel*(field-parallel)).sum(axis=1), 0, atol=1e-12)
    norm = (field**2).sum(axis=1)
    np.testing.assert_allclose(norm, 6 + (6-size) + ((field+boundary)**2).sum(axis=1))
    compact = neighbours.sum(axis=1) == 6
    assert compact.any() and ((~compact) & (size == 6)).any() and (size < 6).any()
    np.testing.assert_allclose(norm[compact], 6)
    assert min(norm[~compact]) >= 6 + 36*float(screening.GAP) - 1e-12
    # Move one compensator away from every compact pair.
    rows = np.flatnonzero(compact)
    charges[rows, order[rows, 0]] = 0
    charges[rows, order[rows, 6]] = 1
    moved = charges[rows] @ common.T
    assert min((moved**2).sum(axis=1)) >= 6.5 - 1e-12


def test_radial_floor_is_unchanged_in_both_strict_branches():
    mesh = loop_phase.level1_chart()
    c, gradient, _ = mesh.matrices()
    link = mesh.seams.index((10, 11))
    x = -gradient[:, 10] + c @ np.arange(c.shape[1])/7
    x[mesh.seams.index((8, 11))] += 1
    np.testing.assert_allclose(x @ gradient[:, [10, 11]], [-3, 0], atol=1e-12)
    for branch in screening.repair_terms(6, 0):
        y = x.copy()
        y[link] += branch.flux
        negative = 10 if branch.left == 5 else 11
        direction = gradient[:, negative]
        radial = direction*(direction @ y)/(direction @ direction)
        np.testing.assert_allclose(radial @ radial / 36, float(screening.STAR))
        np.testing.assert_allclose(radial @ (y - radial), 0, atol=1e-12)


def test_preparation_readers_and_sequential_work():
    assert screening.prepare()[(5, 4, 2)] == F(1, 2)
    local, visibility = np.array(screening.calibrated_star()).T
    np.testing.assert_allclose(local @ local / 36, float(screening.STAR))
    assert min(visibility) > 0.9767
    records, work = zip(*screening.booked_control(), strict=True)
    assert records == (6,) * 4
    np.testing.assert_allclose(
        sorted(work), [0.69631276416, 0.74443208322, 0.83005450665, 0.84883115540]
    )


def test_shortest_word_error_by_level_one_modes():
    mesh = loop_phase.level1_chart()
    c, gradient, area = mesh.matrices()
    m = c / np.sqrt(area)
    lam, u = np.linalg.eigh(m.T @ m)
    lam, u = lam[1:], u[:, 1:]
    theta = 2 * np.arcsin(np.sqrt(lam) / 6)
    nu, omega = 3 * theta, 3 * np.sin(theta)
    modes = m @ u / np.sqrt(36 * lam * omega)
    sites = screening.enrolled(1)[2]
    counts, paths = screening.histories()
    for target in screening.TARGETS:
        for path in paths[target]:
            word = screening.START
            e = -gradient[:, 10]
            cost = 0.0
            for bond in path:
                word, shift = screening.swap(word, bond)
                a, b = [sites[i] for i in screening.TREE[bond]]
                e[mesh.seams.index((min(a, b), max(a, b)))] += shift if a < b else -shift
                q = (e @ modes)**2
                mean = (e @ e - 3) / 36 + (nu - omega) @ q
                cost += np.sqrt(mean**2 + nu**2 @ q)
            np.testing.assert_array_equal(e, -gradient[:, 13])
            assert cost / (len(path) + 1) <= screening.free_error(path, target)
        first = 9 if target[0] == 1 else 7
        assert counts[target][first] == (48 if first == 9 else 9)
        assert sum(counts[target][:first]) == 0


def test_intact_motion_and_detector_limit():
    readings = screening.histories()
    unit, half = [screening.release(*readings, 2, gain) for gain in (F(1), F(1, 2))]
    assert 0 < half[0] < half[1] < unit[0] < unit[1] < 6.01e-12
    assert unit[0] > 3.08e-14
    assert screening.release(*readings, 3, F(1))[0] == 0
    assert screening.release(*readings, 2, F(1, 4096))[0] > 0
    with pytest.raises(ValueError, match="Dyson"):
        screening.release(*readings, 100, F(1))
