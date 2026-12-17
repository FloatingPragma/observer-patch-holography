"""Checks on anonymous signals, timing, position and blind controls."""

import json
from fractions import Fraction
from itertools import pairwise

import numpy as np

from . import (
    pulse_locations as readout,
)
from . import (
    pulse_source as source,
)
from . import (
    reply_chart,
)
from . import (
    reply_pulse as response,
)
from . import (
    station_response as station,
)
from .registration import HERE


def saved(name):
    return json.loads((HERE / (name + ".json")).read_bytes())


def test_exact_separation_and_wrong_protocol():
    b = reply_chart.board()
    ids = response.pool(b)
    targets = response.cases(b)
    tables = response.certified(b, ids)
    results = response.audit(tables, ids, targets, b.names)
    assert results == saved("reply_pulse")["receivers"]
    assert [row["gap_units"] for row in results] == [127, 65]
    assert [row["first_above_21"] for row in results] == [46, 46]
    for i, bank in enumerate(saved("pulse_source")["banks"]):
        # Ten units of noise in the measured tape. No error model
        # enters the calculation of the exact underlying separation.
        tapes = np.array(bank["tapes"])
        mask = 10 * (-1) ** np.arange(response.DURATION)
        names, _, _ = readout.decode(tables[:, i], b.names[ids], tapes)
        closest = np.abs(
            tables[np.searchsorted(b.names[ids], names), i] - (tapes + mask)
        ).max()
        assert closest <= 11 and set(names) == set(b.names[targets])
    classes = response.structure(b, ids, targets)
    assert classes == saved("reply_pulse")["classes"]
    assert [c["tree_classes"] for c in classes] == [2, 4, 6, 7]
    assert [c["leaf_classes"] for c in classes] == [77, 106, 110, 110]
    tree = np.searchsorted(b.names, response.NAMES)
    # For every earlier order find a pair of holders with literally
    # identical face sources. Longer tapes cannot separate such a pair.
    for order in range(3):
        t = response.dictionary(b, tree, order).toarray()
        assert any(np.array_equal(a, d) for i, a in enumerate(t) for d in t[i + 1 :])


def test_firing_has_zero_divergence_and_is_interior():
    b = reply_chart.board()
    q = np.random.default_rng(2701).integers(-70, 70, len(b.area))
    # Around each owner the electric differences telescope. A suppressed
    # seam has equal endpoints and contributes zero.
    ext = q[b.faces] - np.roll(q[b.faces], -1, axis=1)
    inner = (b.data["peers"] >= 0).all(axis=1)
    assert np.all(ext[inner].sum(axis=1) == 0)
    assert not np.any(ext[inner][~b.data["active"][inner]])
    assert np.array_equal(b.boundary[response.instrument(b)], [53, 54])
    assert b.meta["owners"] == 95635
    assert 3**response.DURATION * response.GRID * 10**6 < response.UNIT


def test_independent_dyadic_amplitudes():
    # One Gaussian integer per site in A..G path order. Do not use the
    # generator, fitted signal labels or any floating point phase fit.
    z = [(int(i == 4), 0) for i in range(7)]
    active = [[(4, 5), (0, 1)], [(3, 4), (5, 6)], [(2, 3)], [(1, 2)]]
    tables = []
    for n in range(7):
        row = [a * a + b * b for a, b in z]
        assert sum(row) == 2**n
        tables.append(row)
        after = [(a - b, a + b) for a, b in z]
        for i, j in active[n % 4]:
            a, b = z[i]
            c, d = z[j]
            after[i] = (a - d, b + c)
            after[j] = (c - b, d + a)
        z = after
    assert (
        tables
        == saved("pulse_locations")["grid_numerators_with_monitored_control_last"][:-1]
    )
    assert tables[5][4] == 0 and tables[5][5] == 16
    # Exact scalar products in the projected chart. Coordinates are
    # measured here in sqrt(3)*x/b and y/b relative to E.
    x = [6, 4, 3, 1, 0, 1, 0]
    y = [-2, -2, -1, -1, 0, 1, 2]

    def moments(row):
        weights = [Fraction(t, sum(row)) for t in row]

        def mean(values):
            return sum(w * v for w, v in zip(weights, values, strict=True))

        u, v = mean(x), mean(y)
        h2 = (
            mean([Fraction(a * a, 3) + b * b for a, b in zip(x, y, strict=True)])
            - u * u / 3
            - v * v
        )
        return u, v, h2

    u, v, h2 = moments(tables[1])
    assert h2 == Fraction(1, 3) and moments(tables[2]) == (u, v, 4 * h2)
    p, q, _ = moments(tables[5])
    r, s, _ = moments(tables[6])
    assert ((p - u) * (s - v) - (r - u) * (q - v)) / 3 == Fraction(91, 768)


def test_receivers_and_frames():
    generated = source.run()
    raw = saved("pulse_source")
    for fresh, old in zip(generated["banks"], raw["banks"], strict=True):
        assert fresh["reveal"] == old["reveal"]
        assert fresh["single"] == old["single"] and fresh["leaves"] == old["leaves"]
        np.testing.assert_allclose(fresh["tapes"], old["tapes"], atol=1, rtol=0)
    report = readout.run()
    old = saved("pulse_locations")
    for key in ("frame", "path_stops_b", "raw_determinants", "apparent_velocities_b"):
        np.testing.assert_allclose(report[key], old[key], rtol=0, atol=1e-8)
    assert report["held_out_stops"] == 183
    assert report["probability_rounding_risk"] < 3e-12
    assert report["missing_leaf_risk"] < 5e-14
    assert report["max_raw_frame_difference_b"] < 0.0041
    assert min(report["raw_determinants"]) > 0.117
    assert report["grid_numerators_with_monitored_control_last"][-1][4:6] == [8, 8]
    assert np.allclose(np.array(report["twin_squares"])[:, -1], [79, 75])
    # Every pair of consecutive active sets has a common participant.
    plant, _ = source.registered_tree(reply_chart.board())
    who = [{v for e in layer for v in plant.edges[e]} for layer in plant.layers]
    assert all(a & b for a, b in pairwise(who + who[:1]))


def test_fixed_station_gate():
    fresh = station.run()
    old = saved("station_response")
    for team, other in zip(fresh["teams"], old["teams"], strict=True):
        table = np.array(team["plane"])
        # Exact surface integral for each separation in the calibrated
        # units. The unknown comparisons did not use these coordinates.
        x = np.array([6, 4, 3, 1, 0, 1, 0])
        y = np.array([-2, -2, -1, -1, 0, 1, 2])
        d = ((x[:, None] - x) ** 2 + 3 * (y[:, None] - y) ** 2) / 4
        np.testing.assert_allclose(table, 1 / (1 + d), rtol=0, atol=1e-9)
        np.testing.assert_allclose(team["E_rates"], other["E_rates"], atol=1e-8)
        assert (
            team["full_spectral_error"] < 0.00033
            and team["reversed_spectral_error"] < 0.00033
        )
        assert team["resolved_minimum"] > 10000
        assert team["max_counter_error"] < 0.008
        assert np.allclose(team["E_rates"], [2 / 3, 4 / 9], atol=0.008)
        assert np.allclose(team["height_square_from_pairs"][1:3], [0.25, 1])
        assert np.allclose(
            np.array(team["regularized_answers"])[1:3, 4], [2 / 3, 4 / 9]
        )
        assert team["opposite_width_self"] == 0.2
    assert 0.5 * (1 + 1 / 2) == 0.75 and 0.25 * (1 / 2 + 1 + 1 / 2 + 1 / 4) == 9 / 16
