"""Check signed direction, extra phase report and the information boundary."""

from itertools import permutations, product
import json

import numpy as np
import pytest

from ...row_23.released_onset.compare import read
from ..visibility_calibration.measure import Inference, matrices
from .decode import HERE, OPTICS, OWNERS, contrasts, survey
from .pointer import BITS, verify


def test_signed_openings():
    z, field = read()
    # An impulse must predict the phase change of a separate detector.
    for i, j in permutations(range(3), 2):
        changed = 1 if j < 3 - i - j else 2
        pulse = np.r_[0, np.cumsum(field[:-1, i, j])]
        for other in (0, 3 - changed):
            ratio = z[i, :, other + changed] / z[i, :, other]
            np.testing.assert_allclose(
                ratio, np.exp(-1j * pulse / 18), atol=1e-10, rtol=0
            )
        assert max(abs(1 - np.exp(1j * pulse / 9))) > 1
        # A false assignment of the sign simply reverses the decoder.
        mixed = contrasts(z, i, j, False)
        rev = z.copy()
        rev[i] = z[i][:, np.arange(4) ^ changed]
        np.testing.assert_allclose(contrasts(rev, i, j, False), -mixed)


def test_direct_records():
    saved = json.loads((HERE / "comparison.json").read_text())
    for now, before in zip(survey(), saved["studies"], strict=True):
        for row in before["tests"]:
            row.pop("dephased")
            row.pop("overlap")
        assert now == before


def test_flip_is_detected():
    saved = json.loads((HERE / "readings.json").read_text())
    changed = json.loads((HERE / "readings.json").read_text())
    choices = changed["banks"][1][4][0][0][0]
    choices[0], choices[1] = choices[1], choices[0]
    with pytest.raises(AssertionError):
        verify(saved, changed)


def test_reference_via_optical_prediction():
    # Directly predict the Bell projector from the two-wait visibility bank.
    # No c1 inverses, pointer ancillas or Collider mode vectors enter.
    vis = json.loads((OPTICS / "visibility.json").read_text())
    x, y, _ = matrices(vis)
    model = Inference(x, np.trace(y), 1.16e-10)
    v = model.basis[[vis["seams"].index(p) for p in OWNERS]]
    angle = model.angles
    unit = np.eye(2)
    z = np.diag([1, -1])
    equators = [np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]])]

    def gate(index):
        return np.sign(index) * equators[abs(index) - 1]

    records = json.loads((HERE / "comparison.json").read_text())
    for group in records["studies"]:
        i, j = group["pair"]
        for obs in group["tests"]:
            n = obs["n"]
            a = n * angle
            phase = model.scale * (
                n * (np.eye(3) - v @ v.T) + (v * (np.sin(a) / np.sin(angle))) @ v.T
            )
            loss = model.scale * (v * ((1 - np.cos(a)) / np.sin(angle))) @ v.T
            hit = 0.0
            for spectator in range(2):
                p, q = obs["axes"][spectator if group["announce"] else 0]
                left, right = np.kron(gate(p), z), np.kron(z, gate(q))
                bell = (np.eye(4) + left) @ (np.eye(4) + right) / 4
                np.testing.assert_allclose(bell @ bell, bell)
                np.testing.assert_allclose(
                    np.trace(bell.reshape(2, 2, 2, 2), axis1=0, axis2=2), unit / 2
                )
                W = np.full((4, 3), spectator)
                W[:, [i, j]] = BITS
                for s, t in product(range(4), repeat=2):
                    u, w = W[s], W[t]
                    g = np.exp(
                        -(u - w) @ loss @ (u - w) - 1j * (u @ phase @ u - w @ phase @ w)
                    )
                    hit += g * bell[t, s] / 8
            assert abs(hit - obs["overlap"]) < 8e-9
