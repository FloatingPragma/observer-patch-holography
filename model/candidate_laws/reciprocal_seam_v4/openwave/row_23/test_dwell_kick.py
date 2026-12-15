"""Full placements, independent translations, source and receiver controls."""

import json

import numpy as np

from . import dwell_kick as dk

DATA = json.loads(dk.OUT.read_bytes())
ARMS = ("nominal", "shifted", "electric_off")


def test_replay_and_dft():
    replay = dk.read()
    for arm in ARMS:
        for new, old in zip(replay.pop(arm), DATA[arm], strict=True):
            for k in ("start", "lower", "hits", "held"):
                np.testing.assert_allclose(new[k], old[k], rtol=0, atol=2e-13)
    assert all(v == DATA[k] for k, v in replay.items())
    rng = np.random.default_rng(2026)
    a = rng.normal(size=(2, 3)) + 1j * rng.normal(size=(2, 3))
    rates = np.sum(abs(a @ np.exp(1j * dk.PHASES.T)) ** 2, axis=0)
    np.testing.assert_allclose(dk.cross(rates), (a.conj().T @ a)[[0, 1, 0], [1, 2, 2]])
    assert max(abs(dk.cross(np.full(7, 0.2)))) < 1e-15


def test_cell_translation_independent_of_pulses():
    # Translate either input of the central cell. Each output includes every
    # alternative of the other charge. No overlap between their reached homes.
    s, w, _ = dk.pd.guide(dk.pd.k.c.waves.wiring(False), 1)
    u = dk.sweep(s)
    loc = {(list(word).index(5), list(word).index(1)): i for i, word in enumerate(w)}
    for r in DATA["nominal"][:2]:
        a = r["lower"]
        measured = np.angle(dk.cross(r["hits"])[2])
        for x in (4, 5):
            translated = np.zeros(len(w), dtype=complex)
            for (lower, colour), i in loc.items():
                if 3 <= colour <= 6 and lower != colour + 2:
                    translated[loc[lower, colour + 2]] = u[i, loc[a, x]]
            assert abs(np.linalg.norm(translated) - 1) < 1e-13
            np.testing.assert_allclose(
                u[:, loc[a, x + 2]],
                np.exp(1j * measured) * translated,
                rtol=0,
                atol=2e-12,
            )


def test_held_cancellation_and_connected_kick():
    pilot = json.loads(dk.flight.OUT.read_bytes())
    for arm in ARMS:
        rows = DATA[arm][:4]
        c = dk.cross([r["hits"] for r in rows])
        assert np.min(abs(c)) > 0.062
        # Predict the absolute scale from a different launch's first arrival.
        b2 = np.sqrt(np.array(pilot[arm][0]["sharp"][-1])[:, 0])
        h = np.tile((b2 * (1 - b2)) ** 2, 2)
        if arm != "electric_off":
            np.testing.assert_allclose(
                [r["held"] for r in rows], h[:, None] * [9, 0, 1], atol=2e-12, rtol=0
            )
        # Angle from the unpulsed flight, with different launches and receivers.
        first, second = pilot[arm][:2]
        angle = dk.flight.step(first["fringe"], second["fringe"])[:, 0]
        expected = np.outer(np.r_[angle, -angle], [2, 2, 4])
        np.testing.assert_allclose(
            c, h[:, None] * np.exp(1j * expected), atol=2e-12, rtol=0
        )
        # Stable local phase offsets on each direction and separate positive
        # gains and backgrounds per anchor. Estimate only the paired difference.
        offsets = np.exp(1j * np.array([[2.1, -1.1, 1.0], [1.2, 0.5, 1.7]]))
        phased = (c.reshape(2, 2, 3) * offsets[:, None]).reshape(4, 3)
        ramp = dk.PHASES[:, [1, 2, 2]] - dk.PHASES[:, [0, 1, 0]]
        detected = 3 * h[:, None] + 2 * (phased @ np.exp(1j * ramp.T)).real
        measured = dk.cross(0.15 + np.array([0.5, 0.8, 0.2, 0.3])[:, None] * detected)
        net = np.angle(measured[1::2] * measured[::2].conj())
        unit = 0 if arm == "electric_off" else DATA["w"] / 3
        np.testing.assert_allclose(
            net, np.outer([unit, -unit], [1, 1, 2]), atol=1e-11, rtol=0
        )
    assert 2 * np.arcsin(1e-5 / 0.062) < 0.00033


def test_nearby_charge_defeats_inversion():
    r = DATA["nominal"][-1]
    assert r["lower"] == 9 and 0.0156 < r["held"][1] < 0.0158
    c = dk.cross(DATA["electric_off"][-1]["hits"])
    assert abs(np.angle(c[0])) < 1e-11
    assert 0.14189 < np.angle(c[2]) < 0.14190
    assert abs(c[2]) < 0.89 * abs(c[0])
