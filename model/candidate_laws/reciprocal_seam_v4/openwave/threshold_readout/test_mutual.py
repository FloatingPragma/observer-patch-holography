"""Independent spectral, calibration, pulse and timing controls."""

import json
from pathlib import Path

import numpy as np

from . import mutual as m
from ...runner import check

DATA = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())


def test_replay():
    check(m.read(), DATA)
    assert DATA["exterior_mixed"] == -16
    assert DATA["trials"][0]["observed"] < -0.50
    assert DATA["trials"][1]["observed"] > 0.077
    raw = np.asarray(DATA["responses"])
    assert np.max(abs(raw)) < 13


def test_full_spectrum_and_force():
    chart = DATA["chart"]
    steps, v, *_ = m.s.twins.spectrum(chart)
    u = steps[-1]
    _, fields = m.d.sector(chart, m.s.twins.ZERO)
    a, b = m.AXES
    assert a @ b == 0
    for h in (a, b):
        # Two opposite receiver biases, only the first count. Remove the
        # known exterior scalar separately. The signed guide force is diagonal.
        plus, _ = m.d.sector(chart, h)
        minus, _ = m.d.sector(chart, -h)
        force = (
            plus._generator(plus.layers[0]) - minus._generator(minus.layers[0])
        ) / 2
        np.testing.assert_allclose(
            force, np.diag(2 * fields @ h / 108), atol=1e-14, rtol=0
        )
    aa, bb = [v.conj().T @ ((fields @ h / 4)[:, None] * v) for h in (a, b)]
    np.testing.assert_allclose([aa.diagonal(), bb.diagonal()], 0, atol=1e-12, rtol=0)
    assert (
        abs(np.linalg.norm(aa) ** 2 - 8) < 1e-12
        and abs(np.linalg.norm(bb) ** 2 - 16) < 1e-12
    )
    angles = -np.angle(np.diag(v.conj().T @ u @ v)) % (2 * np.pi)
    x = 1 + np.sin(angles)
    x /= x.sum()
    i, j = np.triu_indices(len(v), 1)
    gap = angles[j] - angles[i]

    def response(freq):
        w = (x[i] - x[j]) * (aa[i, j] * bb[j, i]).real
        return -np.sum(w * np.sin(gap) / (np.cos(freq) - np.cos(gap)))

    assert abs(response(0) - DATA["calibration"]["baseline"]) < 1e-12
    for row in DATA["trials"]:
        freq = 2 * np.pi / row["period"]
        assert abs(response(freq) - row["observed"]) < 4e-6
    # Remove only the calibrated lowest line. The positive answer disappears.
    j0 = (i == 5) & (j == 6)
    aa[i[j0], j[j0]] = 0
    assert response(2 * np.pi / 420) < -0.25


def test_marks_and_shared_paths():
    chart = DATA["chart"]
    steps, *_ = m.s.twins.spectrum(chart)
    _, rho = m.s.launch(steps[-1], m.PORT)
    _, fields = m.d.sector(chart, m.s.twins.ZERO)
    marked = np.diag(np.diag(rho))
    a, b = m.AXES
    for drive, sense in ((a, b), (b, a)):
        trials = m.pulses(chart, steps, drive, fields @ sense / 4, marked, np.eye(5))
        np.testing.assert_allclose(trials[:4], trials[4:], atol=1e-12, rtol=0)

    def ext(h):
        return m.d.m.exterior_square(chart, chart["paths"], h)

    assert (ext(a + b) + ext(-a - b) - ext(a - b) - ext(b - a)) / 4 == -16


def test_budget():
    eps = 1e-9
    lines = DATA["calibration"]["lines"]
    assert sum(line["weight"] for line in lines) < 0.00016
    for row in DATA["trials"]:
        f = 2 * np.pi / row["period"]
        assert row["absolute_weight"] < 4530
        for line in lines:
            w = line["angle"]
            assert abs(w - f) - eps > 0.00028 and w + eps < 0.017
            assert abs(np.cos(w) - np.cos(f)) - eps > 4e-6
            assert 1 - np.cos(w) - eps > 1e-4
            assert np.ceil(np.pi / (2 * abs(w - f))) <= 5507
    low = 0.00016 * 5507 * eps / np.sin(0.00028 / 2)
    t = np.sin(0.101 / 2)
    high = 2 / (t * (128 * t) ** 10)
    assert low + high < 0.000007
    assert 0.00001 + 2 * 1e-7 * 0.017 * (1 / 4e-6 + 1e4) + 0.00016 * eps * 2e7 < 0.001
    assert 6.24 * 4530 * 1e-7 + 13 * 6.31e-6 + 0.000007 + 3.2e-6 < 0.003
