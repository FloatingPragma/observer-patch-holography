"""Reassemble the nonlinear sign response from amplitudes and a joint outcome table."""

import json
from itertools import product
from math import pi

import numpy as np

from . import mark_product as m


def test_distinct_signs_and_actual_pilot():
    n = m.marks.BASE
    row = m.record(n, -1)
    width = m.WIDTH
    start = row["early_stop"]
    length = round(2 * n * m.SPAN)
    k, g = m.marks.shape(width, n)
    stop = np.arange(start, start + length + 3)
    _, means = m.marks.launch(k, g / np.sqrt(row["channels"]), stop, m.marks.blank())
    guide = m.marks.guide
    # Both sign quadratures of each blank path, before the two paths are combined.
    x = guide.read(guide.tapes(length + 2))
    for item in row["rates"]:
        raw = 0
        independent = 0
        locked = 0
        late = (means[item["slip"]] + means[item["slip"] + length]) / 2
        late += means[1 + item["slip"] : length + item["slip"]].sum()
        late /= length
        for j in range(length + 1):
            lag = j + item["slip"]
            weight = (0.5 if j in (0, length) else 1) / length
            e, d = x[lag]
            for h, u, v in product((-1, 1), repeat=3):
                # h is the hidden sign, u controls the E launch, v weights the read.
                pa = (1 + h * u * means[0]) / 2
                pb = (1 + h * v * late) / 2
                psame = (1 + h * v * means[lag]) / 2
                pilot = u * e.real * d.imag + u * e.imag * d.real
                raw += weight * pa * pb * v * pilot / 2
                locked += weight * pa * psame * v * pilot / 2
                independent += weight * pa * v * pilot / 4
        np.testing.assert_allclose(raw, item["product_contrast"], rtol=0, atol=4e-18)
        np.testing.assert_allclose(locked, item["locked_contrast"], rtol=0, atol=4e-18)
        assert abs(independent) < 1e-17


def test_clock_support_and_held_reflection():
    saved = json.loads(m.OUT.read_text())
    current = m.report()
    for launch, previous in zip(current["launches"], saved["launches"], strict=True):
        n = launch["n"]
        k, g = m.marks.shape(m.WIDTH, n)
        length = round(2 * n * m.SPAN)
        start = launch["early_stop"]

        # First sign determined directly by the central difference of the launch.
        def h(i):
            return (
                n
                / 2
                * (
                    np.interp(i + 1, k, g, left=0, right=0)
                    - np.interp(i - 1, k, g, left=0, right=0)
                )
            )

        for prediction, prior in zip(launch["rates"], previous["rates"], strict=True):
            j = prediction["slip"]
            # The far pole is past the pulse. The trapezoidal derivative telescopes here.
            y = start + j
            avg = (
                -n
                / (4 * length)
                * sum(np.interp([y - 1, y, y, y + 1], k, g, left=0, right=0))
            )
            forecast = launch["a"] * prediction["b"] * h(start) * avg
            np.testing.assert_allclose(
                prediction["coefficient"], forecast, atol=1e-11, rtol=0
            )
            np.testing.assert_allclose(
                prediction["coefficient"], prior["coefficient"], atol=1e-11, rtol=0
            )
            np.testing.assert_allclose(
                prediction["product_contrast"],
                prior["product_contrast"],
                atol=2e-18,
                rtol=0,
            )
            np.testing.assert_allclose(
                prediction["pilot"], [-0.5, -0.25, 0][j] / length, atol=1e-15, rtol=0
            )
    early, zero, late = current["launches"][:3]
    left = early["rates"][0]["product_contrast"]
    right = late["rates"][0]["product_contrast"]
    assert early["rates"][0]["locked_contrast"] < -5e-9
    assert left > 7e-11 and abs(left + right) < 1e-17
    assert abs(zero["rates"][0]["product_contrast"]) < 1e-17
    assert early["rates"][2]["coefficient"] < -5
    assert late["rates"][2]["coefficient"] > 1
    np.testing.assert_allclose(
        current["repeated"]["rates"][0]["coefficient"],
        late["rates"][0]["coefficient"],
        rtol=0,
        atol=2e-12,
    )
    gain = (
        2
        * m.marks.BASE**2
        * early["channels"]
        * early["a"]
        * early["rates"][0]["b"]
        / pi
    )
    np.testing.assert_allclose(
        left * gain,
        early["rates"][0]["pilot"]
        * early["empty"] ** 2
        * early["rates"][0]["coefficient"],
        atol=1e-15,
    )


def test_spacelike_control_requires_reversed_guide_order():
    for n in (960, 2560):
        row = m.record(n, -1)
        data = row["ordered"]
        k, g = m.marks.shape(m.WIDTH, n)
        ix = int(np.flatnonzero(k == row["early_stop"])[0])
        a = row["a"]
        b = data["b"]
        assert 0 < b - a < m.SPAN
        h = n * (g[ix + 1] - g[ix - 1]) / 2
        dh = n * n * (g[ix + 2] + g[ix - 2] - 2 * g[ix]) / 4
        assert abs(data["independent"]) < 1e-9
        target = -2 * (a * b) ** 2 * h * dh / m.SPAN
        np.testing.assert_allclose(data["locked"], target, rtol=1e-9, atol=1e-8)
        assert abs(target) > 1
