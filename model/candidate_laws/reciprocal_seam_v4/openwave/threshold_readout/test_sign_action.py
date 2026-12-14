"""Replay the sign measurements and independently check the inverse action."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import null_space

from . import sign_action as m

DATA = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())


def test_held():
    m.verify(m.read(), DATA)
    assert DATA["unit"] == 10**12
    assert DATA["held_layers"] == [[6, 2], [7, 1, 5], [4, 0], [3]]
    assert DATA["phase_signs"] == [1, -1] and DATA["counts"] == [4, 8, 12]
    for side in ("N", "P"):
        row = DATA[side]
        held = row["held"][0] - row["held"][1]  # twice slope in trillionths
        assert held > 20 * 10**9
        for key in ("joint", "crossed", "charge"):
            trial = row[key]
            weights = trial["scales"]
            slope = sum(
                w * (a - b) for w, (a, b) in zip(weights, trial["scores"], strict=True)
            )
            if key == "charge":
                assert slope < -16 * 10**10
            else:
                assert abs(2 * slope - held) <= 2 * sum(weights) + 1
            assert sum(weights) <= (1000 if key == "crossed" else 30000)


def test_prior_pole_count_and_inverse_margin():
    raw = Path(m.h.clock.__file__).with_suffix(".json").read_bytes()
    assert sha256(raw).hexdigest() == DATA["sector_clock_sha256"]
    older = Path(m.h.clock.action.__file__).with_suffix(".json").read_bytes()
    assert (
        sha256(older).hexdigest() == json.loads(raw)["sources"]["staggered_action.json"]
    )
    old = json.loads(older)
    for side in ("N", "P"):
        panel = old[side]
        assert panel["modes"] == 1259
        assert panel["minimum_visible"] / old["unit"] > 0.0023
        assert panel["folded_chord"] / old["unit"] > 3.6e-7
    assert 23000 * 4e-5 + 1e-8 < 1


def test_transpose_and_factor_two_on_an_unrelated_unitary():
    """Mix seven rays and inject two pulses. The inverse must return each drive."""
    rng = np.random.default_rng(2723)
    r = rng.uniform(1, 2, 7)
    r /= np.linalg.norm(r)
    z = null_space(r[None, :])
    a, b = [np.linalg.qr(rng.normal(size=(6, 6)))[0] for _ in range(2)]
    u = z @ a @ np.diag(np.exp(1j * np.arange(1, 7) / 3)) @ b @ z.T + np.outer(r, r)
    inv = z @ np.linalg.inv(z.T @ u.imag @ z) @ z.T
    centre = inv @ u.real + u.real @ inv
    np.testing.assert_allclose(centre, centre.T, atol=1e-12)
    x = np.zeros(7, complex)
    pulses = rng.normal(size=(2, 7))
    for phase in pulses:
        y = u @ (x + 1j * r * phase)
        w = u @ y
        expect = centre @ y.real - inv.T @ x.real - inv @ w.real
        np.testing.assert_allclose(expect, 0, atol=1e-12)
        x = y
    x = np.zeros(7, complex)
    last = x.real
    for phase in pulses:
        y = u @ (x + 1j * r * phase)
        drive = centre @ x.real - inv.T @ last - inv @ y.real
        np.testing.assert_allclose(drive, z @ z.T @ (phase * r), atol=1e-12)
        last, x = x.real, y

    target = np.arange(7) < 3
    first = -u.imag
    second = -(u @ u).imag
    score, scale = m.meter(r, first, second, target)
    arms = r[:, None] * np.where(np.arange(7)[:, None] == 4, [1j, -1j], 1)
    delta = 0
    for row, k in zip(score, scale, strict=True):
        arms = u @ arms
        a, b = row @ (abs(arms) ** 2)
        delta += k * (a - b)
    a, b = target @ (abs(u @ arms) ** 2)
    assert abs(delta - (a - b) / 2) < 1e-12
