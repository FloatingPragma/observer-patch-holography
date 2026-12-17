"""Independent tests of two moving labels and their local signed comparisons."""

from copy import deepcopy
from fractions import Fraction
from itertools import pairwise
from math import sqrt

import networkx as nx
import numpy as np
import pytest

from . import aligned, ends, fan
from .test_motion import same, saved


def test_archived_fan():
    r = fan.read()
    assert r["contacts"] == [
        [3, 0, 10, 8, 7],
        [2, 0, 1, 2, 9],
        [1, 0, 3, 0, 10],
        [3, 4, 1, 2, 17],
    ]
    _, patch = aligned.read()
    ids = np.searchsorted(patch["names"], fan.HOLDERS)
    graph = nx.Graph(
        (i, int(j)) for i, row in enumerate(patch["adjacent"]) for j in row if j >= 0
    )
    for a, b in fan.EDGES:
        g = nx.restricted_view(graph, [], [(ids[a], ids[b])])
        assert not nx.has_path(g, ids[a], ids[b])
    # Even the reverse offers are present. The only exits are at A.
    for a, row in enumerate(r["ports"]):
        for j, (_, v, k, _, offered) in enumerate(row):
            if v not in fan.HOLDERS and a != 1:
                assert not (r["rows"][a][7] >> j & offered >> k & 1)
    bad = deepcopy(r)
    assert bad["ports"][4][2][-1] == 5 and bad["ports"][4][2][2] == 1
    bad["ports"][4][2][-1] = 7
    with pytest.raises(AssertionError):
        fan.validate(bad)


def test_colour_product_on_every_layer():
    # Uniform sum over all six permutations of three distinct colours.
    # Taking any other multiset gives the same symmetric action.
    full, u = ends.plant(other_colours=True)
    reduced, v = ends.plant()
    assert len(u) == 120 and len(v) == 20
    embedding = (u[:, None] == v[None, :]) / sqrt(6)
    np.testing.assert_allclose(embedding.T @ embedding, np.eye(20), atol=1e-14, rtol=0)
    for layer in full.layers:
        np.testing.assert_allclose(
            full._generator(layer) @ embedding,
            embedding @ reduced._generator(layer),
            atol=2e-14,
            rtol=0,
        )
    a, b = ends.raw()
    control = deepcopy(b)
    control["at_six"][0]["both_ends"][0][1] += 1
    with pytest.raises(AssertionError):
        ends.confirm_release(control)
    altered = deepcopy(b)
    altered["at_six"][7]["joint_port_pass"][0][1] += 1e-5
    with pytest.raises(AssertionError):
        ends.range_reports(altered, a)


def test_probabilities_and_earliest_common_stop():
    result = ends.run()
    same(result, saved("endchecks"))
    _, trial = ends.raw()
    subject = result["all_twenty"]
    check = [int(x) / int(subject["denominator"]) for x in subject["numerators"]]
    p = np.array(trial["at_stop"])
    np.testing.assert_allclose(p[6], check, atol=3e-12, rtol=0)
    assert min(check) > 0.000419 and max(check) > 0.43
    # Exchange or stay, with independent alternatives for the two
    # disjoint edges on the middle visit. No amplitude assumptions.
    support = {ends.START}
    for t in range(6):
        assert len(support) < 20
        for k in ends.LAYERS[t % 3]:
            i, j = fan.EDGES[k]
            z = list(range(5))
            z[i], z[j] = j, i
            support |= {(z[u], z[v]) for u, v in support}
    assert len(support) == 20
    a, b = result["lower_at_C_unwatched_and_watched"]
    assert a > 0.6628 and b < 0.375


def test_signed_distances_and_fixed_separation():
    d = saved("endchecks")
    r = np.array(d["squared_ranges"])
    flat = np.array(d["averaged_squared_ranges"])
    c = 1 / sqrt(5)
    # Rebuild from the Gram in a basis with the third pilot withheld.
    gram = np.eye(3) * (1 + c) - c
    k = np.array([[0, 0, 0], [-1, 0, 0], [0, -1, 0], [0, 0, -1], [0, 1, -1]])
    diff = k[:, None] - k[None, :]
    np.testing.assert_allclose(
        np.sum((diff @ gram) * diff, axis=2), r, atol=3e-12, rtol=0
    )
    np.testing.assert_allclose(r - flat, diff[:, :, 2] ** 2 * (1 - c) / 2, atol=3e-12)
    det = (1 + c) ** 2 * (1 - 2 * c)
    assert abs(det - d["six_displacements_abs_det"]) < 1e-12
    assert abs(sqrt(det) / 4 - d["centres_abs_det"]) < 1e-12
    for i, j in d["same_size"]:
        assert abs(r[i, j] - 2 - 2 * c) < 1e-12
    for row in d["terminal"]:
        i, j = row["upper_lower"]
        np.testing.assert_allclose(
            row["A_O_averaged_squares"],
            [r[i, j], r[i, j], flat[i, j]],
            atol=1e-10,
            rtol=0,
        )
        height = (k[j] - k[i]).sum() * sqrt((1 - 2 * c) / 3)
        np.testing.assert_allclose(row["signed_heights"], height, atol=3e-11, rtol=0)
        a = np.array(row["mean_per_write_A"])
        o = np.array(row["mean_per_write_O"])
        np.testing.assert_allclose(a @ d["linear"], o, atol=1e-12, rtol=0)
    assert abs(np.linalg.det(d["linear"]) + 1) < 1e-11
    # The polarizations themselves use the original proper map.
    a, b, polar, spatial = ends.calibration()
    assert abs(np.linalg.det(polar) - 1) < 1e-11
    assert np.linalg.norm(a[2] @ polar - b[2]) > 1.05
    np.testing.assert_allclose(a @ spatial, b, atol=1e-12)
    assert r.max() < 2.61**2
    for root in (2, 4):
        v = r[root, [0, 1, 3]]
        g = (v[:, None] + v[None, :] - r[np.ix_([0, 1, 3], [0, 1, 3])]) / 2
        assert np.linalg.eigvalsh(g).min() > 0.028
    eps = 1e-8
    delta = 3 * eps / (0.000419 - eps)
    error = 3 * sqrt(12) * delta / 2
    assert error < 0.00038 and 4.5 * error * (5.22 + error) < 0.009


def test_centres_from_ranges_only_at_detector_resolution():
    """Allow a planar fit to vary all ten ranges within the error budget."""
    d = saved("endchecks")
    assert d["same_size"] == [[1, 2], [1, 3], [2, 3], [0, 4]]
    # S represents AB, BC and OD relative to AC. It needs no positions.
    midpoints = np.eye(5)[d["same_size"]].mean(axis=1)
    s = midpoints[[0, 2, 3]] - midpoints[1]
    assert np.all(s.sum(axis=1) == 0)
    row_l1 = np.abs(s).sum(axis=1)
    assert row_l1.tolist() == [1, 1, 2]
    a = (1 + 1 / sqrt(5)) / 2
    g = np.array([[a, a / 2, -a / 2], [a / 2, a, 0], [-a / 2, 0, 1 - a]])
    for end in range(2):
        r = np.zeros((5, 5))
        for sighting in d["terminal"]:
            r[tuple(sighting["upper_lower"])] = sighting["A_O_averaged_squares"][end]
        np.testing.assert_allclose(-s @ r @ s.T / 2, g, rtol=0, atol=4e-12)
    # Positive leading minors of G - .022 I, by rational bounds on a.
    lo, hi = Fraction(72360679, 10**8), Fraction(72360680, 10**8)
    assert 5 * (2 * lo - 1) ** 2 < 1 < 5 * (2 * hi - 1) ** 2
    shift = Fraction(22, 1000)
    x, y = lo - shift, 1 - hi - shift
    assert x > 0 and y > 0
    assert x**2 - (hi / 2) ** 2 > 0
    det_lower = x**2 * y - (hi / 2) ** 2 * (1 - 2 * shift)
    assert det_lower > Fraction(8, 100000)
    # Both true and rival lengths may be one tolerance from a report.
    e = 2 * Fraction(38, 100000)
    assert 3 * e * (Fraction(522, 100) + e) < Fraction(12, 1000) < shift


def test_level_four_folded_guide_has_no_common_end_isometry():
    """Test the two reports before pooling them on the gravity comparison."""
    from . import network, registration

    _, graph, links, _ = registration.source(4)
    path = [288, 291, 290, 481, 483, 480]
    pairs = [(links[i, j][0], links[j, i][0]) for i, j in pairwise(path)]
    assert pairs == [(1, 2), (1, 2), (0, 3), (2, 1), (2, 0)]
    assert nx.shortest_path_length(graph, 288, 480) == 5
    assert nx.shortest_path_length(graph, 480, 483) == 1
    plus, minus = np.array(network.read()["hand"])
    n = sqrt(12) * (plus - minus) / 2
    steps = np.array(
        [
            (n[p], -n[q]) if i % 2 == 0 else (-n[q], n[p])
            for i, (p, q) in enumerate(pairs)
        ]
    )
    u, v = n[1], n[0]
    np.testing.assert_allclose(
        steps, [(u, u), (u, u), (v, v), (-u, -u), (-u, -v)], atol=1e-12
    )
    c = 1 / sqrt(5)
    inner = (steps[0] * steps[-1]).sum(axis=1)
    np.testing.assert_allclose(inner, [-1, -c], atol=1e-12)
    # 288 to 480 and 480 back to 483 coincide only in the average.
    a, b = steps.sum(axis=0), -steps[-1]
    np.testing.assert_allclose(a.mean(axis=0), b.mean(axis=0), atol=1e-12)
    joint = np.stack([a, b]).reshape(2, -1) / sqrt(2)
    np.testing.assert_allclose(joint @ joint.T, [[1, c], [c, 1]], atol=1e-12)
    assert np.linalg.matrix_rank(steps.reshape(5, -1), tol=1e-9) == 3
    # No two-colouring by alternating holders extends over this component.
    assert nx.is_path(graph, [576, 2368, 4992, 1280, 384, 576])
