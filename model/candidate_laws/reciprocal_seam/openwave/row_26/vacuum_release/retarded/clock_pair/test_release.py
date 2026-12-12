"""Marker controls and an independent sum over all outgoing two-step paths."""

from collections import defaultdict
import json
from itertools import product

import numpy as np

from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS
from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.clock_pair import (
    release as r,
)


def test_calibration():
    F = json.loads((r.HERE / "readings.json").read_text())["fine"]["gap"]
    high, low = [r.calibrate(sign) for sign in (-1, 1)]
    assert abs(high["bins"][0] - low["bins"][0] - F) < 1e-14
    for blue, trial in zip((-1, 1), (high, low), strict=True):
        assert trial["bins"][1] == trial["bins"][2]
        assert abs(trial["mobility"] - 1 / 32) < 1e-15
        assert trial["weights"] == [blue / 32, -blue / 32]
        cell = r.reading(blue, axis=r.X, visibility=F)
        assert abs(cell["mobility"] - 1 / 8) < 1e-15
        assert cell["weights"] == [blue / 16, -blue / 16]
    for red in (-1, 1):
        cell = r.reading(1, axis=r.X, red=red, visibility=F)
        axial = r.reading(1, red=red, visibility=F)
        assert abs(cell["mobility"] - 1 / 8) < 1e-15
        assert cell["weights"] == [(1 - red) / 16, (red - 1) / 16]
        assert abs(axial["mobility"] - (1 / 32 + red * F / 8)) < 1e-15
        assert axial["outer"] == [-red / 32, red / 32]


def direct(blue, phase, incoming, exterior):
    # All six additional neighbours have labels absent on the marked path.
    # The remaining contacts do not move red, nor touch a path site.
    edges = [(0, 1), (1, 2), (2, 3)]
    heights = [0, 0.5, 1, 1.5]
    extra = ()
    if exterior:
        edges += [(0, 4), (0, 5), (1, 6), (2, 7), (3, 8), (3, 9)]
        heights += [-0.5, 0, 0.5, 1, 1.5, 2]
        extra = (4, 3, 3, 3, 3, 4)

    def hop(words):
        out = defaultdict(complex)
        for state, amp in words.items():
            for a, (i, j) in enumerate(edges):
                row = list(state)
                charge = CHARGE_THIRDS[row[j]] - CHARGE_THIRDS[row[i]]
                row[i], row[j] = row[j], row[i]
                out[tuple(row)] -= amp * np.exp(1j * phase[a] * charge) / 2
        return out

    def pos(state):
        return heights[state.index(r.RED)]

    velocity = mobility = acceleration = 0.0
    for red in (-1, 1):
        psi = {}
        for left, right, mark in product((0, 1), repeat=3):
            word = [r.LOWER] * 4
            word[left], word[3 - right] = [(r.RED, r.BLUE), (r.BLUE, r.RED)][mark]
            sign = (red if (right if mark else left) == 0 else 1) * (
                blue if (left if mark else right) == 0 else 1
            )
            psi[tuple(word) + extra] = sign * incoming[left, right] / np.sqrt(8)
        first = hop(psi)
        second = hop(first)
        acceleration += sum(pos(w) * abs(x) ** 2 for w, x in first.items())
        acceleration -= sum(
            pos(w) * (x.conjugate() * second[w]).real for w, x in psi.items()
        )
        for i in (1, 2):
            step = hop({w: v * pos(w) ** i for w, v in psi.items()})
            if i == 1:
                velocity -= sum((v.conjugate() * step[w]).imag for w, v in psi.items())
                mobility += sum(
                    (v.conjugate() * step[w]).real * pos(w) for w, v in psi.items()
                )
            else:
                mobility -= sum((v.conjugate() * step[w]).real for w, v in psi.items())
    return velocity, mobility, acceleration


def test_full_neighbourhood():
    rng = np.random.default_rng(26129)
    for _ in range(10):
        phase = rng.normal(size=9)
        incoming = np.exp(1j * rng.normal(size=(2, 2)))
        near = (
            incoming[0, 1].conjugate() * incoming[1, 1] * np.exp(4j * phase[0])
        ).real
        far = (
            incoming[1, 0].conjugate() * incoming[1, 1] * np.exp(-4j * phase[2])
        ).real
        for blue, exterior in product((-1, 1), (False, True)):
            expected = [0, 1 / 32, blue * (near - far) / 32]
            np.testing.assert_allclose(
                direct(blue, phase, incoming, exterior), expected, atol=1e-14
            )
