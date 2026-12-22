"""Check both sides of the interval calculation independently of the labelled split."""

import json
from math import asin, pi, sqrt

import numpy as np
import pytest

from model.candidate_laws.duet.experiments.duet_paid import read, release
from . import bands, compare, flight, rest, walk


def saved(path):
    return json.loads((walk.BASE / path).read_bytes())


def graph():
    return tuple(map(tuple, saved("map.json")["neighbours"]))


def test_profiles_against_direct_exchange_at_both_ends_and_interior():
    xs = np.array([0, 1e-8, 0.0015, 0.09, 0.67, 1.4, pi / 2 - 1e-8, pi / 2])
    for n in (256, 1536):
        for x, q in zip(xs, bands.profiles(graph(), n, xs), strict=True):
            v = np.tile(
                [sqrt(bands.H / 3)] * 3
                + [sqrt(1 - bands.H) * np.cos(x), sqrt(1 - bands.H) * np.sin(x)],
                (20, 1),
            )
            signal = np.zeros((20, 5, 1))
            signal[5, :, 0] = v[5]
            wave = flight.advance(signal, v, n)
            np.testing.assert_allclose(
                q, np.sum(wave**2, axis=(1, 2)), rtol=0, atol=2e-10
            )


def test_likelihood_enclosure():
    rng = np.random.default_rng(864)
    panel = [np.exp(rng.normal(size=(2, 48, 20)) * 3) for _ in bands.TIMES]
    for r in (pi / 2**13, pi / 2**19, pi / 2**24):
        x = np.r_[r, pi / 2 - r, rng.uniform(r, pi / 2 - r, 50)]
        bound = bands.scores(graph(), panel, x, r)
        for t in np.linspace(-1, 1, 13):
            assert (bands.scores(graph(), panel, x + t * r) <= bound + 1e-8).all()


def test_aliases_cover_and_independent_failure_of_proportionality():
    payload = bands.report()
    read.compare(json.loads(json.dumps(payload)), saved("bands.json"))
    assert [len(g["bands"]) for g in payload["sets"]] == [2, 1, 1]
    result = compare.report()
    read.compare(json.loads(json.dumps(result)), saved("comparison.json"))
    assert (result["payments"], result["waits"]) == (69088, 4504)
    for s, p in zip((0, 4, 8), result["panels"], strict=True):
        v = release.local_slots(np.zeros(20), s)[5]
        mu = 2 * v[4] / sqrt(bands.H)
        omega = 2 * asin(v[4])
        assert len(p["terms"]) == 2 and len(p["joint"]) == 1
        assert p["joint"][0][0] <= mu <= p["joint"][0][1]
        assert p["omega"][0][0] <= omega <= p["omega"][0][1]
        lo, hi = p["source"]["halves"]
        assert 0 < lo < 1 < hi < 2
        for n in rest.DELAYS:
            v, _, columns = rest.uniform(s, n)
            rows = columns.sum(axis=2)
            residual = rows - v * np.sum(rows * v, axis=1, keepdims=True)
            np.testing.assert_allclose(
                np.sum(residual**2), np.sin(n * omega) ** 2, atol=1e-11, rtol=0
            )
    a, b = result["panels"][1:]
    for key in ("omega", "joint"):
        assert (
            a["source"]["halves"][0] / a[key][0][1]
            > b["source"]["halves"][1] / b[key][0][0]
        )
        assert all(v["possible"] is False for v in result["tests"][key].values())


def test_no_root_selection_or_exclusion_on_inconsistent_panels():
    ends = compare.phases([0] * 6)
    assert len(ends) == 2 and ends[0][0] == 0 and ends[1][1] == pi
    with pytest.raises(ValueError):
        compare.phases([compare.N + 1] * 6)
    assert compare.proportional([{"joint": []}], "joint")["possible"] is None
    null = {"joint": [(0, 0)], "source": {"halves": [0, 1]}}
    other = {"joint": [(1, 2), (4, 8)], "source": {"halves": [1, 1]}}
    assert compare.proportional([null, other], "joint")["common"] == [
        (0.125, 0.25),
        (0.5, 1),
    ]
    assert compare.intersect([(0, 2)], [(2, 3)]) == [(2, 2)]
