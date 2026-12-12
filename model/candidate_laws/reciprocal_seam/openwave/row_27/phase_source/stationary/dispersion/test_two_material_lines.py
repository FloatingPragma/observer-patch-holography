"""Read the charge records without an assumed clock rate. Check level shifts separately."""

import json

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.clock_pair.meter import (
    meter,
)
from model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.dispersion import (
    clock as c,
)

DATA = json.loads((c.HERE / "readings.json").read_text())


def test_one_colour():
    k = c.charge.source.band.k
    _, edges, extra = k.inventory()
    cells = [
        (k.r.LOWER, k.GREEN, k.r.LOWER, k.GREEN),
        (k.r.LOWER, k.GREEN, k.GREEN, k.r.LOWER),
        (k.GREEN, k.r.LOWER, k.GREEN, k.r.LOWER),
    ]
    words = [w + extra for w in cells]
    h = np.zeros((3, 3))
    frames = meter.frames()
    u = frames[0][0]
    for n in (2, 3):
        col, weak = meter.pulse_pair(frames, 0, n * np.pi / 6, n)
        np.testing.assert_allclose(col @ u, u, atol=1e-13)
        np.testing.assert_allclose(
            weak, np.exp(-1j * n * np.pi / 6) * np.eye(2), atol=1e-13
        )
    for i, w in enumerate(words):
        lower = np.array(w[1:3]) == k.r.LOWER
        assert np.dot(lower, [1, -1]) == c.Q[i]
        assert sum(lower) == c.Q[i] ** 2
        for (end, kick), x in k.paths(w, edges).items():
            if end in words:
                h[words.index(end), i] += x * (c.response.F if any(kick) else 1)
    H, _, _, _, _, work = c.isolated()
    np.testing.assert_allclose(h, H + work * np.eye(3), atol=1e-13)


def test_plane():
    G = c.Plane(64)
    assert abs(G[0, 1] + 1 / 6) < 1e-13
    assert abs(G[1, 1] - (1 / 3 - np.sqrt(3) / np.pi)) < 1e-13
    U = c.response.g.U
    for z in ((0, 0), (31, -28), (1, 3)):
        lap = 6 * G[z] - sum(G[tuple(z + u)] for u in U)
        assert abs(lap - int(z == (0, 0))) < 1e-12
    rows = DATA["cross"]
    assert max(abs(r["measured"] - r["expected"]) for r in rows) < 0.0003
    assert rows[0]["error"] > rows[1]["error"] > rows[2]["error"] > 0.1


def test_held_records():
    for setting in DATA["clocks"]:
        for k, record in enumerate(setting["lines"]):
            raw = np.asarray(record["bins"])
            np.testing.assert_allclose(raw.sum(axis=2), 1, atol=5e-12, rtol=0)
            mean = raw @ (c.Q ** (k + 1))
            # Recover the two harmonics from four recorded probabilities.
            M = np.sin(np.outer(c.PULSES, [1, 2]))
            impulse = np.array([1, 2]) @ np.linalg.pinv(M) @ mean.T
            np.testing.assert_allclose(impulse, record["impulse"], atol=1e-12)
            z = record["gap"]
            held = np.column_stack([np.cos(z * c.WAITS), np.sin(z * c.WAITS)])
            coeff = np.linalg.lstsq(held[:4], impulse[:4], rcond=None)[0]
            assert max(abs(held[4:] @ coeff - impulse[4:])) < 1e-7
            assert abs(z - record["pole"]) < 5e-8
    blank, near, far, inverted = DATA["clocks"]
    for k in (0, 1):
        assert abs(blank["lines"][k]["fractional"]) < 1e-10
        ratio = near["lines"][k]["fractional"] / far["lines"][k]["fractional"]
        assert abs(ratio - 16) < 0.01
    assert near["lines"][0]["fractional"] < near["lines"][1]["fractional"] < 0
    assert inverted["lines"][0]["fractional"] > 0 > inverted["lines"][1]["fractional"]


def test_dispersion_and_resonance():
    _, _, X, Y, a, _ = c.isolated()
    for rho in (2, 0.9):
        j = 0.001
        w, e = c.poles(rho, j)
        back, b = c.poles(rho, -j)
        np.testing.assert_allclose(w, back, atol=1e-13)
        assert abs(e - b) < 1e-13
        answer = c.shifts(rho)
        np.testing.assert_allclose(e / j**2, answer["levels"][0], rtol=1e-5)
        np.testing.assert_allclose(
            (w / [X, X + Y] - 1) / j**2, answer["fractional"], rtol=1e-5
        )
        assert answer["imag"][2] > 0 > answer["levels"][2]
    for trial in DATA["resonance"]:
        lo, hi = trial["gaps"]
        assert abs((hi - lo) / (2 * trial["j"]) - a) < 0.0001
        assert min(trial["powers"]) > 0.1
