"""Checks on the earliest paths and on the separate proper-volume proposal."""

from math import asin, pi, sqrt
import json

import numpy as np
import pytest

from . import shell_events as e


def test_two_reports_and_independent_front():
    data = json.loads(e.OUT.read_bytes())
    assert data["holders"] == 24 and data["taps"] == [10, 11, 12, 13]
    panel = e.probes()
    for key, mark, eligible, sender in [
        ("E", 1 / 4, 7 / 8, 11),
        ("D", 1 / 8, 27 / 32, 13),
        ("D_aligned", 1 / 8, 31 / 32, 13),
    ]:
        v = np.zeros(24, complex)
        v[10:14] = e.ARMS[key] / sqrt(2)
        for shift in (0, 1, 0):
            a = v[shift : len(v) - shift].reshape((-1, 2))
            a[:] = ((1 - 1j) * a + (1 + 1j) * a[:, ::-1]) / 2
        assert 1 - abs(v[sender]) ** 2 == pytest.approx(eligible)
        for d, row in enumerate(data["protocols"][key], 1):
            actual = e.trial(panel, e.ARMS[key], d)
            silent = e.trial(panel, e.ARMS[key], d, insert=False)
            assert row["receiver"] == actual["receiver"] == sender + d
            assert row["records"] == actual["records"] == [1 + d, 3 + d]
            for name, p in [
                ("first", mark / 2**d),
                ("second", eligible / 2**d),
                ("joint", mark / 4**d),
            ]:
                assert row[name] == pytest.approx(p, abs=1e-14)
                assert actual[name] == pytest.approx(p, abs=1e-14)
                assert silent[name] == pytest.approx(
                    p if name == "first" else 0, abs=1e-14
                )
            assert row["first"] * row["second"] / row["joint"] == pytest.approx(
                eligible
            )
            # One interior write between the two fronts on each selected arm.
            assert row["joint"] / (mark / 4**d) == pytest.approx(1)


def test_clock_control():
    raw = json.loads(e.OUT.read_bytes())
    u, v = 0.25, 0.5
    blank = e.survey(u, v)
    mass = e.survey(u, v, 0.001)
    lapse = e.survey(u, v, tilt=0.01)
    for name, p in zip(
        ("blank", "mass", "lapse_only"), (blank, mass, lapse), strict=True
    ):
        assert raw["control"][name] == pytest.approx(p)
        assert p["volume"] == pytest.approx(p["local_weight"], abs=2e-15)
    assert mass["fixed_coordinate"] == pytest.approx(
        blank["fixed_coordinate"], abs=1e-16
    )
    assert (
        mass["volume"] > blank["volume"]
        and mass["fixed_emitter"] > blank["fixed_emitter"]
    )
    assert (
        lapse["volume"] == blank["volume"]
        and lapse["fixed_emitter"] > blank["fixed_emitter"]
    )

    def cap(r):
        return 2 * pi * (asin(r) - r * sqrt(1 - r * r))

    assert blank["volume"] == pytest.approx(cap(v) - cap(u), abs=2e-15)
    # Outgoing radial crossings fit the same static window as pulse_window.
    assert np.arctanh(v) - np.arctanh(u) + 0.005 / sqrt(1 - u * u) < 0.32
    src = json.loads(e.OUT.with_name("shell_readout.json").read_bytes())
    for p, row in zip(src["predictions"], raw["conditional"], strict=True):
        mu = p["energy_from_stress"] / 4
        h = 1e-7
        lo, hi = (e.survey(u, v, t * mu) for t in (-h, h))
        slope = (hi["volume"] - lo["volume"]) / (2 * h)
        log_rate = np.log(hi["fixed_emitter"] / lo["fixed_emitter"]) / (2 * h)
        assert row["eta_dlog_emitter_count"] == pytest.approx(log_rate, abs=1e-8)
        assert row["eta_dvolume"] == pytest.approx(slope, abs=1e-8)
        assert row["eta_dvolume"] == pytest.approx(
            p["shells"][-1]["required_eta_volume_slope"]
        )
