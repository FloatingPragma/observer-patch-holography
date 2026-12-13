"""Examine electric sensitivity with a full-aperture delay check."""

from pathlib import Path
import json

import numpy as np

from . import pair_vertex_null as n

r = n.r
DATA = json.loads(Path(n.__file__).with_suffix(".json").read_bytes())
CHARGED = json.loads(Path(r.__file__).with_suffix(".json").read_bytes())


def test_replay_and_signs():
    n.verify(n.read(), DATA)
    pure = np.array(DATA["pure"]) / r.UNIT
    charged = np.array(CHARGED["registered"]) / r.UNIT
    assert pure[2, 4] > 0.00484 and pure[3, 4] < 0.000282
    assert (charged[2, 4] - charged[3, 4]) - (pure[2, 4] - pure[3, 4]) > 0.00574
    assert pure[0, 4] < pure[1, 4] and charged[0, 4] > charged[1, 4]


def test_rank_prediction_and_harmonic():
    swap, p1, o1, p2, o2 = np.array(DATA["local"]) / r.UNIT
    g = np.arcsin(np.sqrt(swap))
    left, right = g * (1 - 2 * o1) / p1, g * (1 - 2 * o2) / p2
    assert abs(left + 1 / 36) < 1.0e-10 and abs(right - 1 / 36) < 1.0e-10
    s, ids, distance, _ = n.p.setup()
    for x, y in zip(*np.where(ids >= 0), strict=True):
        low, h = sorted((x, y))
        assert low + 4 * (11 - low) + 4 * h + (11 - h) == 55 + 3 * (h - low)
        assert abs(108 * s.electric[ids[x, y]] - 11 - 3 * (h - low)) < 1.0e-12
    assert max(distance) == 11
    assert 1.0e-10 * r.M * 3 * (11 * 3.3 + 6 * 1.1) < 0.000027
    magnitudes = []
    for slope, row, key in zip(
        (0.0, (right - left) / 2),
        DATA["quadratures"],
        ("pure", "registered"),
        strict=True,
    ):
        a, b, u, ports = r.sweep(calibration=(g, slope))
        observations = DATA[key] if key == "pure" else CHARGED[key]
        if slope:
            assert np.linalg.norm(u - r.sweep()[2], 2) < 4.0e-9
        predicted = np.array([r.wave_train(u, ports, w) for w in r.FREQ]) / r.UNIT
        np.testing.assert_allclose(
            predicted, np.array(observations) / r.UNIT, atol=1.0e-8, rtol=0
        )
        q = 2 * np.array(row) / r.UNIT - 1
        measured = q[0] + 1j * q[1]
        magnitudes.append(abs(measured))
        assert abs(measured - np.trace(a) / 66) < 4.0e-9
        power = np.linalg.matrix_power(a, r.M)
        assert np.linalg.norm(power, 2) < 0.00038
        # First Fourier harmonic of the traced delay through M terms.
        tail = power @ power.conj().T
        assert abs(np.trace(a @ (np.eye(66) - tail)) / 66 - measured) < 1.5e-7
        np.testing.assert_allclose(
            b @ b.conj().T, np.eye(66) - a @ a.conj().T, atol=1.0e-12, rtol=0
        )
    assert magnitudes[0] - magnitudes[1] > 0.00746
