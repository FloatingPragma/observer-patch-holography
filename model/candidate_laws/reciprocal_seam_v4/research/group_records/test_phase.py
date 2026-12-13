"""Independently rotate the six colour axes and compare the complete projector menu."""

import json
from pathlib import Path
import numpy as np

from . import phase
from ...runner import check


def test_pairings_and_phase():
    report = phase.read()
    check(report, json.loads(Path(phase.__file__).with_suffix(".json").read_text()))
    a = np.zeros((3,) * 6)
    for w, v in phase.camera.camera.singlet(((0, 1), (2, 3), (4, 5))).items():
        a[tuple(i - 1 for i in w)] = v / np.sqrt(48)
    b = a.swapaxes(1, 2)
    forward = (a + 1j * b) / np.sqrt(2)
    reverse = forward.conj()

    def odd(v, pairs):
        for i, j in pairs:
            v = (v - v.swapaxes(i, j)) / 2
        return float(np.vdot(v, v).real)

    for row in report["exact"]["pairings"]:
        m = row["pairs"]
        mixture = (odd(a, m) + odd(b, m)) / 2
        np.testing.assert_allclose(
            [odd(forward, m), odd(reverse, m), sum(row["odd_numerators"]) / 768],
            mixture,
            rtol=0,
            atol=1e-14,
        )
        assert mixture <= 0.5 + 1e-14

    def moments(v):
        xyz = np.asarray(
            [
                [[0, 1, 0], [1, 0, 0], [0, 0, 0]],
                [[0, -1j, 0], [1j, 0, 0], [0, 0, 0]],
                np.diag([1, -1, 0]),
            ]
        )
        y = v
        for i, op in enumerate(xyz):
            y = np.moveaxis(np.tensordot(op, y, axes=(1, i)), 0, i)
        return [np.vdot(v, y).real, np.vdot(y, y).real]

    np.testing.assert_allclose(
        [moments(x) for x in (a, b, forward, reverse)],
        [[0, 1 / 6], [0, 1 / 6], [1 / 12, 1 / 6], [-1 / 12, 1 / 6]],
        rtol=0,
        atol=1e-14,
    )
    for modes in report["reports"].values():
        for name, row in modes.items():
            mean = 0 if name == "held" else 1 / 27
            np.testing.assert_allclose(
                [row["plus"], row["minus"], row["zero"], row["mean"]],
                [1 / 27 + mean / 2, 1 / 27 - mean / 2, 25 / 27, mean],
                rtol=0,
                atol=1e-12,
            )
