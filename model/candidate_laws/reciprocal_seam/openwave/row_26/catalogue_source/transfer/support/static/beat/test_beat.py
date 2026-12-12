"""Order measurements without the all-late versus all-early shortcut."""

from itertools import product
import json
import numpy as np
from . import read as r


def test_replay():
    assert r.run() == json.loads((r.HERE / "readings.json").read_bytes())


def parity_banks(m, q, copy=False, linear=0):
    # Expand all 2^m matter branches. Extra and arbitrary normalized field
    # amplitudes on every intermediate order represent unread correlations.
    rng = np.random.default_rng(31 + q)
    bits = np.array(list(product([0, 1], repeat=m)))
    env = rng.normal(size=(len(bits), 4)) + 1j * rng.normal(size=(len(bits), 4))
    env /= np.linalg.norm(env, axis=1)[:, None]
    env[-1] = env[0]
    # A sharp incoming field on the m links. Its sum against the write
    # is fixed by Gauss. Individual values here are deliberately nonuniform.
    base = np.arange(m, dtype=float)
    base -= (q + np.sum(base)) / m
    cost = np.sum((base + bits) ** 2, axis=1) - np.sum(base**2)
    phases = np.exp(1j * (-cost / 108 + linear * np.sum(bits, axis=1) / m))
    arm = env * phases[:, None] / np.sqrt(len(bits))
    if copy:
        arm = np.column_stack([arm * (bits[:, 0] == z)[:, None] for z in (0, 1)])
    # Each X maps b to 1-b, each Y adds i*(-1)^b. Sum both parity
    # probabilities after the setting correction, then average settings.
    powers = np.sum(bits, axis=1)
    signs = (-1.0) ** (bits @ bits.T)
    values = (1j**powers) * (signs @ np.sum(arm * arm[::-1].conj(), axis=1))
    assert np.max(abs(values.imag)) < 1e-13
    p = (1 + values.real * (-1.0) ** (powers // 2)) / 2
    assert min(p) >= 0 and max(p) <= 1
    return np.array([p[powers % 2 == j].mean() for j in (0, 1)])


def test_full_parity_and_sealed_record():
    receipt = json.loads((r.HERE / "readings.json").read_bytes())
    for case in receipt["contacts"]:
        m = case["exchanges"]
        for load in case["calibrations"]:
            q = load["enclosed"]
            measured = parity_banks(m, q)
            np.testing.assert_allclose(
                measured, np.array(load["banks"][1]) / r.SCALE, rtol=0, atol=5.1e-11
            )
            np.testing.assert_allclose(
                parity_banks(m, q, copy=True), [0.5, 0.5], rtol=0, atol=1e-14
            )


def test_calibration_and_changed_interaction():
    for m in (5, 6):
        for phase in (-0.3, 0.21):
            z = [
                2**m * complex(*(parity_banks(m, q, linear=phase) - 0.5))
                for q in (0, 3, 6)
            ]
            assert abs((z[1] / z[0]) ** 2 - z[2] / z[0]) < 1e-12
            assert abs(np.angle(z[1] / z[0]) / 6 - 1 / 108) < 1e-13
            # A sector-dependent extra phase can evade a single calibration.
            assert abs((z[1] / z[0]) ** 2 - z[2] / z[0] * np.exp(0.001j)) > 0.0009
