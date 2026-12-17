"""Check the local detector from the generators and challenge its inverse."""

import json

import numpy as np
import pytest

from . import axis_bulk as b
from . import axis_tapes as t
from . import axis_words as w


def test_signed_integer_floor():
    rng = np.random.default_rng(14782)
    x = rng.integers(-2 * w.SCALE, 2 * w.SCALE, (2, 3, 280))
    y = rng.integers(-2 * w.SCALE, 2 * w.SCALE, (2, 280, 4))
    x[0, 1] = 2 * w.SCALE
    y[0, :, 2] = -2 * w.SCALE
    exact = (x.astype(object) @ y.astype(object)) // w.SCALE
    assert np.array_equal(w.fixed_product(x, y), exact)


def test_detector_and_integer_residual():
    proof = json.loads(b.CERT.read_bytes())
    step = w.constrained_step()
    assert proof["local_writes"] == [9, 18, 27, 36, 45, 54]
    assert proof["source"] == json.loads(json.dumps(w.apparatus()[0]))
    assert (
        w.apparatus()[0]["manifest_sha256"]
        == "da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07"
    )
    np.testing.assert_allclose(
        w.calibrated_period(), t.native_period(), rtol=0, atol=1e-14
    )
    for trial, home in zip(proof["panels"], w.HOMES, strict=True):
        rows = w.effects(step, home)
        left = w.inverse_estimate(rows)
        cert = w.certificate(rows, left)
        assert cert["total_residual_billionths"] < 8000
        assert cert["inverse_gain_upper"] <= 9000
        assert abs(cert["inverse_gain_upper"] - trial["inverse_gain_upper"]) <= 1
        raw = t.responses(home)
        assert np.linalg.norm(rows / w.SCALE - w.dual(raw)) < 54 * 18100 / w.SCALE
        np.testing.assert_allclose(raw.sum(0), np.eye(20), atol=1e-13)
        # A map that discards every frequency cannot certify completeness.
        with pytest.raises(AssertionError):
            w.certificate(rows, np.zeros_like(left))


def test_charge_blind_to_exchange_of_neutral_letters():
    # With only a charge flag the complement commutes with every layer
    # and all retained measurements. The neutral preparation is distinct.
    _, _, init, labels = w.apparatus()
    alt = np.where(labels == 1, 1, 4 - labels)
    j = {tuple(row): i for i, row in enumerate(labels)}
    perm = np.array([j[tuple(row)] for row in alt])
    np.testing.assert_array_equal(init[perm], init[:, ::-1])
    for u in t.native():
        np.testing.assert_allclose(u[perm][:, perm], u, atol=1e-14)
    for home in w.HOMES:
        assert np.array_equal(labels[perm, home] == 1, labels[:, home] == 1)
        row = t.responses(home)
        d = (row[:, 0, 0] - row[:, -1, -1]).real
        assert np.sum(abs(d)) > 0.25


def test_fresh_local_trials_match_unnamed_records():
    data = json.loads(b.INPUT.read_bytes())
    for k, home in enumerate(w.HOMES):
        pane = data["panels"][k]
        assert pane["observer"] == data["source"]["holders"][home]
        measured = t.responses(home)
        for name, x in t.launches().items():
            z = pane["local_words"][name]
            hist = np.asarray(z["counts"])
            rates = b.mean(measured, x)
            assert len(hist) == 729 and hist.min() >= 0 and hist.sum() == t.N
            assert np.linalg.norm(rates - hist / t.N) < 1e-7
            assert np.max(abs(rates - np.asarray(z["rate_units"]) / t.UNIT)) < 2e-14


def test_booked_surveys_return_all_stocks_and_active_flux():
    from itertools import pairwise

    import networkx as nx

    routes = nx.Graph(t.EDGES)
    for home in w.HOMES:
        for first in range(7):
            for second in range(7):
                route = [6]
                for goal in (home, first, second, home):
                    route.extend(nx.shortest_path(routes, route[-1], goal)[1:])
                for word in t.rim_budget.n.WORDS:
                    for colour in (1, 2, 3):
                        start = [*word, colour]
                        labels = start.copy()
                        readings = dict.fromkeys(t.EDGES, 0)
                        for leg in (route, route[::-1]):
                            for i, j in pairwise(leg):
                                assert labels[i] == colour
                                a, c = sorted((i, j))
                                z = t.turn_records.swap_term(
                                    labels[a], labels[c], readings[a, c]
                                )
                                assert z.amplitude == 1
                                labels[a], labels[c], readings[a, c] = (
                                    z.left,
                                    z.right,
                                    z.flux,
                                )
                        assert not any(readings.values()) and labels == start
