"""Independent endpoints, a phase sensitivity control and a static Gauss solve."""

import json
from pathlib import Path

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_26.operational_coarea.rotating_rim.clock_depth.measure import (
    N,
    collider,
    enroll,
    observe_duration,
    quotient,
    release,
)

DATA = json.loads(Path(__file__).with_name("readings.json").read_bytes())


@pytest.mark.collider
def test_electrical_readings():
    wiring, _ = release(2, 22)
    build, _, _ = collider()
    for p in DATA["panels"]:
        c = build(enroll(wiring, 22, p["closed"]), observer=22)
        mat = np.zeros((c.owners, c.S))
        mat[c.seam_a, np.arange(c.S)] = 1
        mat[c.seam_b, np.arange(c.S)] = -1
        q = np.zeros((c.owners, 7))
        q[[2, 8, 29], :] = 1
        q[22, :] = -3
        for k, r in enumerate(p["clocks"]):
            a, b = r["edge"]
            q[a, k + 1] = 0
            q[b, k + 1] = 1
        field = np.linalg.lstsq(mat, q, rcond=None)[0]
        assert np.max(abs(mat @ field - q)) < 1e-10
        for k, r in enumerate(p["clocks"]):
            a, b = r["edge"]
            (edge,) = np.flatnonzero(mat[a] * mat[b] == -1)
            values = field[edge, [0, k + 1]] * mat[a, edge]
            assert np.max(abs(values * 1e9 - r["static"])) < 0.501
            scale = sum(values)
            assert abs(scale * 28 / 108) < np.pi / 4
            delta = observe_duration(r["counts"], r["static"])
            assert delta == r["normalized"] and delta[0] < 24 / 108 < delta[1]


def test_injected_layer_phase():
    for i, p in enumerate(DATA["panels"]):
        lapse = p["sheet_layer"][1]
        ref = p["clocks"][2 * i]
        for j, row in enumerate(p["clocks"]):
            if i == j // 2:
                continue
            ratio = quotient(row["normalized"], ref["normalized"])
            assert 0.99988 < ratio[0] < 1 < ratio[1] < 1.00012
            # Alter the relative rate of the two stationary arms at the second
            # event, keeping the measured nuisance phases and magnitudes.
            z = 2 * np.array(row["counts"]) / N - 1
            v = z[..., 0] + 1j * z[..., 1]
            change = (lapse - 1) * 24 * sum(row["static"]) / 108e9
            v[1] *= np.exp(-1j * change * np.array([1, 1, -1, -1]))
            kk = np.rint(N * (1 + np.stack([v.real, v.imag], axis=-1)) / 2)
            injected = quotient(observe_duration(kk, row["static"]), ref["normalized"])
            assert injected[0] < lapse < injected[1]
            assert not injected[0] <= 1 <= injected[1]
