"""Compare the readings against independent field and observer checks."""

import json

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.radiation import (
    flight as p,
)


def test_readings_and_source_work():
    ref = (
        p.HERE.parents[3]
        / "row_26/vacuum_release/retarded/cold/region/disk/readings.json"
    )
    work = json.loads(ref.read_text())["384"]["data"]["20"]["readings"]
    result = p.run()
    p.verify(result, json.loads((p.HERE / "readings.json").read_text()))
    for item in result["trials"]:
        np.testing.assert_allclose(
            item["work"], work[f"disk/{item['s']}/4"]["energy"], rtol=1e-13
        )
        np.testing.assert_allclose(item["ratio"], 1, atol=0.026)
        for band in item["windows"]:
            np.testing.assert_allclose(band["ratios"], 1, atol=0.06)
    controls = result["controls"]
    early, first, late = [controls["by_age"][str(i)] for i in (0, 280, 300)]
    assert abs(early["delay"][0]) < 1e-16
    assert first["delay"][0] > 0 > first["theta"]
    assert late["theta"] > 0 > late["delay"][0]
    assert controls["per_trial"]["theta"] < 0 < min(controls["per_trial"]["delay"])


def test_transfer_against_two_fields_and_signed_laps():
    r = 96
    _, source = p.packet(9, r)
    response = p.contrast(source, r)
    assert np.array_equal(response, p.contrast(-source, r))
    assert not p.contrast(source * 0, r).any()
    _, j = p.incoming()
    current = -j[:, None] * response
    # Resolve both pilot signs and all ages before summing.
    t = 56
    v = p.lens.signal(t)[t, 0]
    b = source[t : t + 4 * r + 1]

    def loop(x):
        return p.W * p.V ** (p.W**2) * np.sin(p.W * x / p.K) / 2

    direct = ((loop(b + v) - loop(b - v)) / 2 - loop(v)).sum(axis=0)
    np.testing.assert_allclose(direct, current[t], atol=2e-15)

    # Independent update of z and B on a wrap-free torus.
    actual = p.propagate(p.kernel(r), current)
    z = np.zeros((384, 384))
    field = np.zeros_like(z)
    cols = np.array([r - 1, int(p.BETA * r) - 1, r - 2, r])
    assert abs(cols[:, None] - p.ROW).max() + p.END < 384
    for n, j in enumerate(current):
        np.testing.assert_allclose(field[cols, 2], actual[n], atol=1e-15)
        z[p.ROW, 0] += j
        field -= p.H * (
            6 * z - sum(np.roll(z, tuple(u), axis=(0, 1)) for u in p.lens.hold.U)
        )
        z += p.H * field


def test_injected_angle_and_delay():
    n = np.arange(p.END + 1)
    y = np.sin(np.pi * n / p.END) ** 6
    r = 128
    x = np.array([r, r * p.BETA, r - 1, r + 1])
    for tilt in [-0.002, 0.002]:
        variation = -np.gradient(y)[:, None] * (1 + tilt * (x - r) / p.C)
        measurement = p.readings(r, y, variation)
        np.testing.assert_allclose(measurement["delay"][0], 1, atol=0.001)
        np.testing.assert_allclose(
            [measurement["theta"], measurement["local"]], tilt, atol=1e-14
        )
