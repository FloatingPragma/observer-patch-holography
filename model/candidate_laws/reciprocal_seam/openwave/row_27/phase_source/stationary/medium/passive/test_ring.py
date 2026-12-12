"""Independent traces, charge rephasing and finite differences."""

import json
import numpy as np

from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS
from model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.medium.passive import (
    ring as r,
)

DATA = json.loads((r.HERE / "ring.json").read_text())


def test_gauge_and_current():
    Q = np.array(CHARGE_THIRDS)[r.WORDS]
    assert not Q.sum(axis=-1).any()
    rng = np.random.default_rng(27831)
    z, phi, axis = rng.normal(size=(3, 6))
    G = np.exp(1j * Q @ z)
    shift = z - np.roll(z, -1)
    np.testing.assert_allclose(
        r.operator(phi + shift), G[:, None] * r.operator(phi) * G.conj(), atol=2e-14
    )
    assert abs(r.curvature(phi, shift)[-1]) < 1e-11

    def free(t):
        return -np.log(np.exp(-np.linalg.eigvalsh(r.operator(phi + t * axis))).sum())

    h = 0.001
    diff = (free(h) + free(-h) - 2 * free(0)) / h**2
    assert abs(diff - r.curvature(phi, axis)[-1]) < 1e-8


def test_winding_trace():
    # Recover the 7- and 8-contact counts by Fourier projection of powers.
    theta = 2 * np.pi * np.arange(17) / 17
    values = np.array(
        [
            np.linalg.eigvalsh(6 * np.eye(r.N) - 2 * r.operator(np.ones(6) * u / 6))
            for u in theta
        ]
    )
    for n in (7, 8):
        counts = np.rint(np.fft.fft((values**n).sum(axis=1)).real / 17).astype(int)
        bins = {
            str(int(k)): int(a)
            for k, a in zip(np.fft.fftfreq(17, 1 / 17), counts, strict=True)
            if a
        }
        assert bins == DATA["certificate"][f"counts{n}"]


def test_sign_and_range():
    assert DATA["weighted"] > DATA["certificate"]["lower"] > 1 / 50000
    assert len(DATA["finite"]) == 6
    for x in DATA["finite"]:
        ratio = x["shift"] * x["radius"] ** 3 / DATA["stiffness_coefficient"]
        assert 1 < ratio < 1.03 and abs(ratio - x["ratio"]) < 1e-10
        assert abs(x["eight_turn_ratio"] - 1) < 1e-8
