"""Check the signed inverse, geometry, propagation and price by independent routes."""

from dataclasses import replace

import numpy as np
import pytest
from scipy.sparse import diags

from . import clock, reading, solid, survey
from ..joint_price import bath
from ..pair_source import loops


@pytest.fixture(scope="module")
def bank():
    return survey.acquire()


def signatures(curl, weights):
    lookup = {}
    for j in range(len(weights)):
        col = curl[:, j].tocoo()
        order = np.argsort(col.row)
        lookup[tuple(col.row[order])] = (weights[j], tuple(col.data[order]*col.data[order[0]]))
    return lookup


def test_recover_hidden_chart_despite_orientation_noise_and_permutation(bank):
    reports, (curl, area) = bank
    rng = np.random.default_rng(515)
    order = rng.permutation(curl.shape[0])
    reverse = np.argsort(order)
    signs = diags(rng.choice([-1, 1], size=len(order)), dtype=np.int64)
    shuffled = signs @ reports.drop[order, :][:, order] @ signs
    shuffled.data += rng.uniform(-.9, .9, shuffled.nnz)*survey.ERROR
    ports = {a: [reverse[i] for i in links] for a, links in reports.ports.items()}
    decoded = survey.reconstruct(survey.Reports(ports, shuffled))
    expected = signatures((signs @ curl[order, :]).tocsc(), np.rint(6*area))
    assert len(expected) == len(area) == len(decoded.area6)
    assert signatures(decoded.edges, decoded.area6) == expected
    damaged = reports.drop.copy()
    damaged.data[0] += .00437
    with pytest.raises(ValueError):
        survey.reconstruct(replace(reports, drop=damaged))


def test_closed_degree_one_surface_and_rejected_folds(bank):
    graph = survey.reconstruct(bank[0])
    values, modes = solid.solve(graph)
    points = solid.coordinates(graph, values, modes)
    full, mesh, removed = solid.triangles(graph)
    assert len(removed) == 5
    with pytest.raises(ValueError, match="Fold"):
        solid.cover(points, full)
    with pytest.raises(ValueError):
        solid.cover(points, mesh[:-1])
    rotated = [(w, v, u) for u, v, w in points]
    assert solid.cover(points, mesh) == solid.cover(rotated, mesh)
    # Independent determinant sum in the original face order and floating point.
    triads = modes[np.array(mesh), :3]
    unscaled = abs(np.linalg.det(triads)).sum()/6
    assert abs(unscaled-solid.volume(graph, values, modes)["volume"]) < 1e-14
    corrupted = modes.copy()
    corrupted[0, 0] += .001
    with pytest.raises(ValueError):
        solid.coordinates(graph, values, corrupted)


def test_two_frequencies_on_each_side_and_static_null():
    theta = np.array([0., .053, .057, .091, .124, .455, 1.18])
    weights = clock.window()
    n = np.arange(len(weights)+clock.LAG+1)
    reported = np.cos((n[:, None]+.5)*theta)/np.cos(theta/2)
    for lag in (0, 1, clock.LAG):
        row = clock.taps(weights, lag)
        answer = 4*np.sin(theta/2)**2*np.cos(lag*theta)*(theta < clock.CUTOFF)
        np.testing.assert_allclose(row @ reported, answer, atol=clock.allowance(), rtol=0)
        assert np.linalg.norm(row, 1) < .009


def test_closed_loop_and_all_static_gradients(bank):
    g = survey.reconstruct(bank[0])
    _, d, _ = loops.geometry()
    assert (d.T @ g.edges).nnz == 0
    values, modes = solid.solve(g)
    cycle = g.edges.T @ (g.edges @ modes[:, :3])
    np.testing.assert_allclose(cycle, g.area6[:, None]*modes[:, :3]*values[:3]/6,
                               atol=1e-14, rtol=0)
    # A library with duplicate responses cannot distinguish two copies.
    with pytest.raises(ValueError):
        reading.match(np.ones((2, 1)), np.ones(1), 1e-9)


def test_reversible_changed_rule_retains_release_and_first_stop(bank):
    data, (curl, area) = bank
    links = reading.edges_of(data.ports)
    x = np.zeros((curl.shape[0], 2))
    x[links, (0, 1)] = 1.
    field = x.copy()
    flux = np.zeros((curl.shape[1], 2))
    flux -= loops.H*(curl.T @ field)
    field += loops.H*(curl @ (flux/area[:, None]))
    np.testing.assert_allclose(x-field, data.drop[:, links].toarray(), atol=1e-15)
    ordinary = field+loops.H*(curl @ ((flux-loops.H*(curl.T @ field))/area[:, None]))
    # Reverse the two shears at even stops on the changed rule.
    field -= loops.H*(curl @ (flux/area[:, None]))
    flux += loops.H*(curl.T @ field)
    np.testing.assert_allclose(field, x, atol=1e-15)
    np.testing.assert_allclose(flux, 0., atol=1e-15)
    np.testing.assert_allclose(ordinary[links, (0, 1)], 41/81, atol=1e-15)


def test_held_square_and_direct_work():
    output = reading.compare()
    assert output["slow_counts"] == [0, 3, 3, 9]
    assert output["least_cycle"] > .00028
    assert output["surface"]["triangles"] == 3342
    assert 4.12921 < output["surface"]["normalized"] < 4.12922
    assert output["surface"]["normalized_error"] < .00014
    two, three, four = output["errors"]
    assert max(three) < 1e-14 and min(*two, *four) > 1e-7
    field = bath.field()
    low = field.theta[:3] @ field.alpha[:3, 1:]**2
    fraction = low/(field.theta @ field.alpha[:, 1:]**2)
    assert min(fraction) > .0011 and max(fraction) < .00155
    left, right = output["deadlines"]["lengths"]
    assert left[0]-left[1] > .0017 and right[1]-right[0] > .0017
    first, second = output["deadlines"]["signals"]
    np.testing.assert_allclose(first, np.diag([1/9, -1/9]), atol=1e-14)
    assert min(abs(second[0][1]), abs(second[1][0])) > .014
    for row in output["banks"]:
        assert row["raw_ranks"] == [2, 3, 4]
        assert min(row["raw_floors"]) > .049
        assert row["slow_floor"] > 1e-9
        assert min(row["rank_errors"][0]) > 6e-9
        assert max(row["rank_errors"][1]) < 1e-11
        assert [(a, b) for a, b, _ in row["matches"]] == [(1622, -1), (1601, 1)]
        assert all(gap > 1.5e-8 for _, _, gap in row["matches"])
        np.testing.assert_allclose(row["work"], low, atol=1e-10, rtol=0)
