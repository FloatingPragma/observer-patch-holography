"""Independent angular sums and a fixed error budget on the observer inversion."""

import json
from math import sqrt

from flint import arb, ctx
import numpy as np
import pytest

from . import two_dates as m


DATA = json.loads(m.OUT.read_text())


def angular(offset, r, e, shift):
    # Sum over four azimuths and the two Gauss points in each occupied bin.
    _, q = m.t.rim.sky.signs(shift / m.t.N)
    stops = np.flatnonzero(q)
    z = (stops[:, None] - m.CENTER - offset + np.array([-1.0, 1.0]) / (2 * sqrt(3))) / r
    x = np.cross(e, [0, 0, 1])
    x /= np.linalg.norm(x)
    y = np.cross(e, x)
    n = z[:, :, None, None] * e + np.sqrt(1 - z * z)[:, :, None, None] * np.array(
        [x, y, -x, -y]
    )
    nx = n @ m.U
    density = 2 * abs(nx)
    bit = np.sign(nx) * q[stops, None, None]
    signed = density * bit / (16 * r)
    return DATA["price"] * np.r_[signed.sum(), np.einsum("ijk,ijkl->l", signed, n)]


def test_inversion_and_azimuth():
    rec = m.report()
    for (name, r, e, dates), row, saved in zip(
        m.CASES, rec["rows"], DATA["rows"], strict=True
    ):
        assert name == row["case"] == saved["case"]
        raw = np.array(row["raw"])
        for key in ("raw", "pooled"):
            np.testing.assert_allclose(row[key], saved[key], atol=2e-13, rtol=0)
        ans = row["recovered"]
        assert abs(ans["age"] - 480) < 1e-5
        assert abs(ans["sweeps_per_unit"] - 16 * (dates[1] - dates[0])) < 1e-5
        np.testing.assert_allclose(
            ans["energies"], rec["solo_energy"], atol=1e-6, rtol=0
        )
        for j, slot in enumerate(ans["slots"]):
            assert abs(slot["date"] - dates[j]) < 1e-6
            assert abs(slot["delay"] - r) < 1e-5
            np.testing.assert_allclose(slot["direction"], e, atol=1e-7, rtol=0)
            assert abs(slot["power"] - rec["sign_total"]) < 1e-9
            for x, v in enumerate((0, 6)):
                obs = raw[j, x] - np.r_[rec["baseline"], 0, 0, 0]
                np.testing.assert_allclose(
                    obs, (-1) ** j * angular(dates[j], r, e, v), atol=1e-14, rtol=0
                )
        if dates == (-30, 30):
            for shift, v in zip((0, 6), row["pooled"], strict=True):
                assert (
                    abs(v - m.t.run(r / m.t.N, e[0], shift)["home_rates"][-1]) < 1e-13
                )


def test_hidden_calibrations_and_held_dates():
    rows = {r["case"]: r for r in DATA["rows"]}
    far = np.array(rows["far"]["raw"])
    clock = np.array(rows["clock"]["raw"])
    short = np.array(rows["short"]["raw"])
    np.testing.assert_allclose(
        rows["far"]["pooled"], rows["clock"]["pooled"], atol=1e-13, rtol=0
    )
    assert abs(far[0, 0, 0] - far[1, 0, 0]) < 1e-13
    assert abs(clock[0, 0, 0] - clock[1, 0, 0]) > 1.9e-7
    np.testing.assert_allclose(far[:, :, 0], short[:, :, 0], atol=1e-13, rtol=0)
    assert abs(far[0, 0, 1] - short[0, 0, 1]) > 3.1e-7
    slots = m.measure(120, m.U, (-30, 30), (-30, 30))[:, :, 0] - DATA["baseline"]
    np.testing.assert_allclose(slots.diagonal(), 0, atol=1e-13, rtol=0)
    assert min(slots[0, 1], slots[1, 0]) > 3.5e-7
    blind = m.measure(120, np.array([0.0, 1, 0]), (-30, 30))
    other = m.measure(120, np.array([0.0, 0, 1]), (-30, 30))
    np.testing.assert_allclose(blind, other, atol=1e-13, rtol=0)
    with pytest.raises(ValueError, match="projection"):
        m.recover(blind, DATA["baseline"], DATA["price"], DATA["blank"])
    with pytest.raises(ValueError, match="cut"):
        m.measure(30, m.U, (-30, 30))


def measure_bounds(row, data, err):
    b = arb(data["baseline"], err)
    k = arb(data["price"], err)
    c = arb(data["blank"], err)
    dates, delays, scores = [], [], []

    def norm(x):
        return sum(a * a for a in x).sqrt()

    for j, slot in enumerate(row["raw"]):
        y1, y2 = [[arb(a, err) for a in y] for y in slot]
        s = (-1) ** j
        delta = s * (y2[0] - y1[0])
        a = -6 * s * (y1[0] - b) / delta
        v = [
            s * (u2 - u1) / ((6 - 2 * a) * delta)
            for u1, u2 in zip(y1[1:], y2[1:], strict=True)
        ]
        w = (1 if delta > 0 else -1) * v[0] / norm(v)
        h = (w + (w * w + 8).sqrt()) / 2
        axis = ((h * h - 1) / 3).sqrt()
        r = h / (2 * axis * norm(v))
        q = abs(delta) * r * r / (6 * k * axis)
        dates.append(a)
        delays.append(r)
        scores.append(q)
    t = 16 * (dates[1] - dates[0])
    age = (15 * dates[1] - 17 * dates[0]) / 2
    return delays, t, age, [2 * age * q / (c * c) for q in scores]


def test_finite_resolution():
    with ctx.workprec(128):
        for (_, r, _, dates), row in zip(m.CASES, DATA["rows"], strict=True):
            delays, t, age, energies = measure_bounds(row, DATA, "1e-12")
            assert all(abs(a - r) < 0.6 for a in delays)
            assert abs(t - 16 * (dates[1] - dates[0])) < 0.24 and abs(age - 480) < 0.12
            assert all(abs(a - DATA["solo_energy"]) < 0.2 for a in energies)
