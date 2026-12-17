"""Check both the inequality and attainment without optimizing any weights."""

import json
from itertools import product

import numpy as np

from . import drift_planes as d


def test_saved_certificate():
    calculated = d.run()
    deposit = json.loads((d.r.HERE / "drift_planes.json").read_bytes())
    for got, stored in zip(calculated["homes"], deposit["homes"], strict=True):
        for key in (
            "full_score",
            "residual_bound",
            "two_by_two_minor",
            "score_allowance",
        ):
            assert abs(got[key] - stored[key]) < 1e-8
        assert got["lower_bound_full"] > 0.2223
        assert got["lower_bound_given_BC"] > 0.051
    assert calculated["homes"][1]["lower_bound_given_BC"] > 0.139
    assert all(g["checked"] == 39 for g in calculated["geometry_material_A_E"])
    assert all(
        g["minimum_singular"] > 0.029 for g in calculated["geometry_material_A_E"]
    )


def test_every_combination_and_each_own_plane():
    # Classify all 10^4 assignments including repeated and collinear hits.
    # Material coordinates come from the opposite endpoint's signed pilots.
    p = d.m.b.track.pilot_frame()
    paths = np.array(list(product(range(10), repeat=4)))
    masks = np.array([[s in allowed for s in d.SITES] for allowed in d.GROUPS.values()])
    hits = masks[np.arange(4), paths].sum(axis=1)
    width = np.linalg.svd(p[paths] - p[d.START], compute_uv=False)[:, -1]
    assert min(width[hits > 2]) > 0.029
    assert (hits[width < 1e-9] <= 2).all()
    assert (hits[width > 1e-9] == 4).any()
    # If the third coordinate is dropped not a single tetrahedron survives.
    p[:, 2] = 0
    assert not np.any(np.linalg.svd(p[paths] - p[d.START], compute_uv=False)[:, -1])


def test_sharp_coupling_against_native_gates():
    # This comparison uses neither the interval implementation nor its
    # ordered basis. It also checks that the omitted tenth entry is matched.
    source, _ = d.r.born.archive()
    law, words, _, start, _ = d.r.born.release(source)
    upper = np.argmax(words == 4, axis=1)
    lower = np.argmax(words == 5, axis=1)
    idx = [d.m.PAIRS.index(tuple(sorted(q))) for q in zip(upper, lower, strict=True)]
    coupling = json.loads((d.r.HERE / "drift_planes.json").read_bytes())["coupling"]
    coord = d.m.b.track.pilot_frame()
    weight = 0.0
    table = np.zeros((4, 10))
    for key, amount in coupling["weights"].items():
        path = np.array([int(q) for q in key])
        table[np.arange(4), path] += amount
        if np.linalg.matrix_rank(coord[path] - coord[d.START], tol=1e-9) == 3:
            weight += amount
    for row, delay in zip(table, d.GROUPS, strict=True):
        x = law.evolve(3 * delay, start)
        np.testing.assert_allclose(
            np.bincount(idx, weights=abs(x) ** 2), row, atol=2e-12, rtol=0
        )
    assert abs(weight - 0.222763657364978) < 1e-12
    direct = d.direct(source)
    assert direct["totals"][1] < 1.88
    assert abs(direct["totals"][0] - 2 - 2 * weight) < 2e-12
