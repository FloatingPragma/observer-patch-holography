"""Check the sector reduction against native faces and a chronological quantum update."""

import gzip
from itertools import product
import json

import numpy as np
import pytest

from model.candidate_laws.duet import candidate as duet
from model.candidate_laws.duet.experiments.duet_paid import read, release
from . import audit, bands, decode, flight, rest, walk


def saved(name):
    return json.loads((walk.BASE / name).read_bytes())


def test_complete_faces_match_native_hand_probabilities_and_phases():
    sim = walk.opening()
    empty, occupied = flight.hands(sim)
    np.testing.assert_allclose(
        abs(np.array([empty[0], occupied[0]])) ** 2,
        [decode.P, decode.Q],
        rtol=0,
        atol=1e-14,
    )
    for charge in (5, 13):
        if charge != 5:
            sim.debit()
            sim.deposit(charge)
        for f, homes in enumerate(sim.face_homes):
            for mask in product((0, 1), repeat=5):
                op = duet.Opportunity("face", f, 0)
                old = sim.hands[:, 4].copy()
                rec, reads = sim.compare(
                    op,
                    recorded_choices=[{"answer": ("ready", "wait")[b]} for b in mask],
                )
                assert rec["before"] == rec["after"]
                assert rec["outcome"] == ("waiting" if any(mask) else "stable")
                for h, b, answer in zip(homes, mask, reads, strict=True):
                    amp = (occupied if h == charge else empty)[b]
                    assert abs(answer["probabilities"][b] - abs(amp) ** 2) < 2e-14
                    assert abs(sim.hands[h, 4] / old[h] - amp / abs(amp)) < 2e-14
        release.seal(sim)


def test_literal_face_order_and_all_slots():
    sim = walk.opening()
    amps = flight.hands(sim)
    _, q, outputs = flight.arms(8, 256)
    m = 24
    bits, coeff = flight.observe(q, amps, 9, m, np.random.default_rng(625))
    for one, expected in zip(bits, coeff, strict=True):
        # Apply the whole instrument, including its common phase, in face order.
        state = np.sqrt(q).astype(complex)
        seen = np.zeros(20, int)
        for _ in range(m // 3):
            for hs in sim.face_homes:
                for h in hs:
                    b = 1 - int(one[h, seen[h]])
                    seen[h] += 1
                    local = np.full(20, amps[0][b])
                    local[h] = amps[1][b]
                    state *= local
                    state /= np.linalg.norm(state)
        assert np.all(seen == m)
        overlap = np.vdot(state, np.sqrt(q) * expected)
        assert abs(abs(overlap) - 1) < 1e-12
    posterior, likelihood = decode.posterior(q, bits.sum(axis=-1), m)
    np.testing.assert_allclose(posterior, coeff, rtol=0, atol=2e-11)
    assert np.isfinite(likelihood).all()
    graph = tuple(map(tuple, saved("map.json")["neighbours"]))
    vector, forward, back, _ = decode.arm(graph, 8, 256)
    np.testing.assert_allclose(q, vector, rtol=0, atol=1e-11)
    for actual, prediction in zip(outputs, (forward, back), strict=True):
        np.testing.assert_allclose(
            actual.reshape(100, 20), prediction, rtol=0, atol=1e-11
        )


def test_replay_opening_and_reject_missing_contacts_or_false_prices():
    rows = json.loads(gzip.decompress((walk.BASE / "walks.json.gz").read_bytes()))
    assert walk.campaign(walk.opening(), 2) == rows[:2]
    with pytest.raises(ValueError, match="only 26"):
        walk.recover(list(walk.visits(rows[:1105])))
    assert walk.report()["first"] == 1106
    rows[0][0][3][2] += 1
    with pytest.raises(AssertionError):
        list(walk.visits(rows[:1]))
    with pytest.raises(AssertionError):
        audit.capture(saved("map.json")["neighbours"], [[13, 0, []]])
    with pytest.raises(ValueError, match="separation"):
        decode.weight(19000, 1000, 20000, 1000)


def test_complete_rest_replay_at_first_delay():
    raw = json.loads(gzip.decompress((walk.BASE / "rest.json.gz").read_bytes()))
    assert rest.panel(walk.opening(), 0, 1) == raw[0][0]


def test_flights_and_outcome_blind_echo_predictions():
    graph = tuple(map(tuple, saved("map.json")["neighbours"]))
    earlier = list(bands.payment_echo(graph, bands.payment()))
    result = audit.report()
    read.compare(json.loads(json.dumps(result)), saved("results.json"))
    assert (result["payments"], result["waits"], result["controls"]) == (
        27581,
        1796,
        384,
    )
    for p, (s, t, m, forecast) in zip(result["panels"], earlier, strict=True):
        assert (p["split"], p["steps"], p["per_home"]) == (s, t, m)
        low, high = p["work"]["halves"]
        assert low < 1 < high
        assert (0 < low and high < 2) == (m == 192)
        e = p["echo"]
        lo, hi = e["interval"]
        assert e["forecasts"]["collapse"] < lo < hi < 1
        assert all(
            lo < a < hi
            for a in [
                forecast,
                *(e["forecasts"][k] for k in ("marks", "graph", "real")),
            ]
        )
    assert sum(p["echo"]["conditional_gain"] for p in result["panels"]) > 300
    for name in ("ignore_marks", "undisturbed", "collapse"):
        assert sum(p["forward"][name] for p in result["panels"]) > 0
