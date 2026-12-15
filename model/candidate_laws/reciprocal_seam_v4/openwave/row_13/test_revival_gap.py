"""Check the two-frequency certificate and the cost and recurrence controls."""

import json
from math import exp, sqrt

import numpy as np
from scipy.linalg import expm

from . import revival_gap as r


def test_recomputed_certificate():
    actual = r.read()
    saved = json.loads(r.OUT.read_bytes())
    for got, want in zip(actual.pop("offsets"), saved.pop("offsets"), strict=True):
        np.testing.assert_allclose(
            got.pop("tails"), want.pop("tails"), rtol=0, atol=2e-8
        )
        for a, b in zip(got.pop("wide"), want.pop("wide"), strict=True):
            assert a["count"] == b["count"]
            assert abs(a["row_floor"] - b["row_floor"]) < 2e-7
        assert got == want
    a, b = actual.pop("compact"), saved.pop("compact")
    for key in ("real_moments", "allowances"):
        np.testing.assert_allclose(a[key], b[key], rtol=0, atol=2e-7)
    assert actual == saved


def test_filter_arithmetic():
    report = json.loads(r.OUT.read_bytes())
    lines = report["compact"]
    means, errors = (np.array(lines[k]) for k in ("real_moments", "allowances"))
    assert np.all(means[0] - errors[0] > 0)
    assert max(np.array([0.48, 0.18]) @ (means + errors) + 0.34) < 0.376
    assert r.GAP - 2 * r.CROP >= 16
    assert r.GUARD + r.fg.LOW > 46
    assert [s["offset"] for s in report["offsets"]] == list(range(7))
    for s in report["offsets"]:
        assert sum(s["tails"]) + 1e-5 < 0.002
        for case in s["wide"]:
            assert case["row_floor"] - 1e-5 > 0.985
    norm = sqrt(2 * (1 - 0.985)) + 2 * (exp(0.002) - 1)
    assert norm**2 / 2 < 0.016
    assert (sqrt(0.376) + 0.6 * sqrt(0.016)) ** 2 < report["probability_upper"] == 0.48


def test_short_panel_and_omitted_contacts():
    # Replay all overlapping and separated charge orders by direct elementary
    # updates. Compare to sparse matrices, including adjoint reversal.
    _, slots, _ = r.fg.launch.work_order.chart()

    def panel(radius):
        pos, _, phase, layers = r.flight.prepare(221 - radius, 221 + radius, slots)
        start = np.flatnonzero(np.all(pos == r.SITES[0], axis=1))[1]

        def run(reverse):
            y = np.zeros((len(pos), 4), complex)
            y[start, [0, 3]] = 1
            edge = []
            for n in range(14):
                layer = layers[(-n - 1 if reverse else n) % 7]
                if radius <= 4:
                    mat, odd, rows = r.matrix(phase, layer)
                    edge.append(np.linalg.norm(y[rows], axis=0)[[0, 3]])
                    x = y[:, [0, 0, 3, 3]]
                    if reverse:
                        x[odd, 2:] *= -1j
                        z = mat.T @ x
                    else:
                        z = mat @ x
                        z[odd, 2:] *= -1j
                r.flight.visit(y, phase, layer)
                if radius <= 4:
                    np.testing.assert_allclose(
                        y[:, [0, 3]], z[:, [0, 3]], rtol=0, atol=2e-14
                    )
            return y[start, [0, 3]], np.array(edge)

        return run(False), run(True)

    ((reference, _), _) = panel(9)
    for width in (2, 4):
        (forward, fw), (back, bw) = panel(width)
        np.testing.assert_allclose(forward, back, rtol=0, atol=2e-14)
        diff = abs(reference - forward)
        assert np.all(diff < r.exit_error(fw, bw))
        if width == 2:
            assert min(diff) > 0.06
        else:
            assert max(r.exit_error(fw, bw)) < 0.5


def test_separated_control_price_and_phase():
    _, slots, _ = r.fg.launch.work_order.chart()
    # Independent one-rank propagation, including compensating electric
    # phase at each step. These inputs additionally need the contact error.
    for sites, price in zip(
        (r.fg.launch.MATCH, r.fg.launch.TWIN), r.PRICE, strict=True
    ):
        assert min(np.diff(sites)) >= r.GAP
        assert min(sites) >= 54 and max(sites) <= 399
        charges = np.zeros(450, int)
        charges[list(sites)] = (1, -3, 1)
        assert sum((-3 + np.cumsum(charges)[4:449]) ** 2) == 5601 + price
        overlap = 1
        for slope, start in zip((5, -21, 9), sites, strict=True):
            vec = np.zeros(446, complex)
            vec[start - 4] = 1
            b = slope / 108
            phase = np.exp(-1j * b * (np.arange(4, 450) - start))
            swap = expm(
                -1j * (np.diag([0, b]) + np.pi / 4 * np.array([[1, -1], [-1, 1]]))
            )
            for k in range(7 * r.LAG):
                left = np.flatnonzero(slots[4:449] == k % 7)
                pair = np.stack([left, left + 1])
                acted = (swap @ vec[pair]) * phase[left]
                vec *= phase
                vec[pair] = acted
            overlap *= vec[start - 4]
        assert (overlap / 1j**r.LAG).real > 0.99
