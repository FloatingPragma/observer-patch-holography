"""Separate algebra, conditional angular laws and native delivery controls."""

import numpy as np
from . import orientation as orient


def test_central_turns():
    g = np.random.default_rng(349)
    a, b = g.normal(size=(2, 100)) + 1j * g.normal(size=(2, 100))
    theta = g.normal(size=100) * 25
    radii = (abs(b), abs(a))
    base = orient.sine(a, b)
    turned = (a * np.exp(1j * theta / 3), b * np.exp(-1j * theta / 2))
    np.testing.assert_allclose(orient.sine(*turned), base, atol=5e-14)
    np.testing.assert_allclose(
        orient.forecast(turned, radii), orient.forecast((a, b), radii), atol=1e-14
    )
    np.testing.assert_allclose(orient.sine(a.conj(), b.conj()), -base)
    np.testing.assert_array_equal(orient.sine(a, 0 * b), 0)
    # A pure central turn, even with either block negative, has zero odd part.
    np.testing.assert_allclose(
        orient.sine(a.real * np.exp(1j * theta / 3), b.real * np.exp(-1j * theta / 2)),
        0,
        atol=5e-14,
    )


def test_weight():
    angles = 2 * np.pi * np.arange(160) / 160
    for a, b, r, t in [
        (1j, 2, 4, 5),
        (2 + 1j, -1j, 4, 3),
        (0, 1j, 4, 2),
        (2 - 0.5j, 1 - 1j, 3, 7),
    ]:
        u = r * np.exp(1j * angles)
        v = t * np.exp(1j * angles)
        density = np.exp(-((abs(u - a) ** 2)[:, None] + (abs(v - b) ** 2)[None, :]) / 6)
        sine = np.sin(3 * np.angle(u)[:, None] + 2 * np.angle(v)[None, :])
        predicted = orient.forecast((np.array([a]), np.array([b])), (r, t))
        np.testing.assert_allclose(
            predicted, (sine * density).sum() / density.sum(), atol=1e-14
        )


def test_conditional_bet():
    s = np.array([0.5, 0.9, 0.03, 0.7])
    m = np.array([-0.64, 0.3, 0.2, 0.05])
    evidence = []
    for signs in np.ndindex(*(2,) * 4):
        stats = orient.Score()
        stats.add(m, s * (2 * np.array(signs) - 1))
        evidence.append(np.exp(stats.report()["log_e"]))
    np.testing.assert_allclose(np.mean(evidence), 1.0, atol=1e-14)


def test_actual_pair_and_controls():
    pair = next(p for p in orient.measure.archives() if p[0] == "L2-9093")
    result = orient.evaluate([pair], 1)
    assert result["first"]["n"] == 162
    assert result["later"]["n"] == 43 * 162
    for outcome in result.values():
        assert outcome["energy"] > 0
        assert outcome["shifted"]["n"] == outcome["n"]


def test_observation_mask():
    pair = next(p for p in orient.measure.archives() if p[0] == "L2-9093")
    (info, tape, signs), _ = pair[1]
    contrast = tape["lo"] - tape["hi"]
    masked = {"lo": contrast, "hi": np.zeros_like(contrast)}
    original = orient.reader.replay(info, tape, signs, stop=8)["loop"]
    limited = orient.reader.replay(info, masked, signs != 0, stop=8)["loop"]
    np.testing.assert_array_equal(original, limited)
