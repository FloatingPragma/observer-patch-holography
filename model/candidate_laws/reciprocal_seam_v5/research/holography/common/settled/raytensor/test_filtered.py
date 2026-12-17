"""Admission, polar calibration, counts and centre verification on each chart."""

import json
from math import pi, sqrt

import numpy as np

from . import experiment, filtered, local, pairs, panel


def saved(name):
    return json.loads((local.HERE / (name + ".json")).read_text())


def test_all_receivers_and_inputs():
    v, w, _ = panel.design()
    fs = panel.settings()
    vsq = (v * v).sum(axis=1)
    arrivals = np.stack([filtered.tickets(f, v) for f in fs])
    g = np.array([float(f.normal[0]) for f in fs])
    x = np.array([f.normal[1:] for f in fs], float) / g[:, None]
    ideal = np.array([(float(f.gain) * float(f.normal[0])) ** 2 / 32 for f in fs])
    np.testing.assert_allclose(arrivals @ w, ideal, rtol=0, atol=1e-14)
    q = arrivals * w / ideal[:, None]
    expect = (3 * (1 + x @ v.T) ** 2 + np.outer(1 / g**2, 1 - vsq)) * (2 * w / 7)
    np.testing.assert_allclose(q, expect, atol=2e-13, rtol=0)
    for mixed in [False, True]:
        for f in fs:
            _, table = pairs.latent(f, mixed)
            _, sign = panel.observe(f, mixed)
            b = sign / float(f.gain)
            incidence = np.array(table[:, 0] - table[:, 1], float) / w
            predicted = b @ b / 6 - (x @ b) ** 2
            np.testing.assert_allclose(
                q @ incidence * 18 / float(f.gain) ** 2,
                predicted / 28,
                atol=2e-13,
                rtol=0,
            )
            np.testing.assert_allclose(
                4 / g * predicted / 28,
                3 * pi / 28 * 4 / (3 * pi * g) * predicted,
                atol=2e-14,
                rtol=0,
            )


def test_exposure():
    bank = saved("filtered")
    experiment.replay(filtered.run(), bank)
    width = bank["width"]
    for i, r in enumerate(bank["receipt"]):
        for key in ["full", "sharp_position", "mixed", "shuffled"]:
            side = r[key]
            for misses, *hits in side["miss_odd_even_absent"]:
                assert misses > 0 and sum(hits) == filtered.N
            assert (
                abs(side["action"] - (r["single_bank"] if key == "full" else 0.0))
                < width
            )
        if i in [0, 7, 10]:
            for name in ["required_raw", "required_corrected"]:
                assert abs(r["full"]["action"] - r[name]) > width


def test_polar():
    bank = saved("local")
    experiment.replay(local.run(), bank)
    for i, row in enumerate(bank["rows"]):
        for key in ["main", "first_present", "mixed"]:
            entry = row[key]
            lo, _, hi = entry["read"]
            assert lo < entry["predicted"] < hi
            for sign, arm in [(1, "high"), (-1, "low")]:
                counts = np.array(entry[arm]["signs_and_blanks"])
                assert (counts.sum(axis=1) == local.N).all()
                for z, data in zip([-local.TILT, local.TILT], counts, strict=True):
                    assert abs(data[0] / (data[0] + data[1]) - (1 + z) / 2) < sqrt(
                        26 / (2 * (data[0] + data[1]))
                    )
        lo, _, hi = row["main"]["read"]
        assert lo < row["tangent"] < hi
        assert (
            abs(row["from_action"] - row["tangent"])
            < 4 * saved("filtered")["width"] / filtered.K + 0.0001
        )
        if i in [0, 7, 10]:
            for alt in ["post_launch", "corrected"]:
                assert row[alt] < lo or row[alt] > hi
