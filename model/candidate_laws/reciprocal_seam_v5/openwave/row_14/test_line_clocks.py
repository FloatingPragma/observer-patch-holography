"""Receiver calibration, held electric reading and bounds including winding."""

import json
from itertools import product

import numpy as np

from . import line_clocks as lc


def read(stem):
    return json.loads((lc.HERE / f"{stem}.json").read_bytes())


def test_same_world_price_and_held_bit():
    data, ref, selected = lc.report(), read("line_clocks"), read("selector")
    assert data["holder"] == selected["homes"][5] == 1557806464
    assert data["manifest"] == selected["manifest"]
    for k in ("holder", "manifest", "unit", "stops"):
        assert data[k] == ref[k]
    for key in ("N", "P"):
        for name, val in data[key].items():
            np.testing.assert_allclose(val, ref[key][name], atol=3, rtol=0)
        prior = [selected[key]["target"][0], selected[key]["next_price"]]
        np.testing.assert_allclose(data[key]["price"], prior, atol=3, rtol=0)
        raw = np.array(data[key]["ports"]) / data["unit"]
        z0, z1, z5 = map(lc.fringe, raw)
        step = z1 / z0
        assert abs(step**5 * z0 - z5) < 1e-7
        assert abs(raw[2, 0] - raw[0].mean() - (step**5 * z0).real) < 1e-7
        assert abs(z5) > 0.13
        # With a distinguishing unread record the four rates coincide.
        for rates in raw:
            assert abs(lc.fringe([rates.mean()] * 4)) == 0
        d = np.diff(data[key]["price"]).item() / data["unit"]
        assert abs(z5 - z0 * np.exp(-5j * d)) > (0.28 if key == "N" else 0.078)


def test_joint_variance():
    # Independent second moment from the registered generator.
    g = lc.u.profile.source.guide(False)
    profile, ref = read("profile"), read("line_clocks")
    for label in ("N", "P"):
        x, _ = lc.lines(g, label, profile)
        v = 0
        for layer in lc.u.split_cost.LAYERS:
            h = g.generator(layer) @ x
            v += (abs(h) ** 2).sum(0) - (x.conj() * h).sum(0).real ** 2
            x = g.layer(layer) @ x
        np.testing.assert_allclose(
            v, np.array(ref[label]["sum_variance"]) / ref["unit"], atol=1e-7, rtol=0
        )


def test_unknown_conversion_and_cyclic_variance():
    ref = read("line_clocks")
    phase, price = [], []
    for key, bound in zip(("N", "P"), (0.82, 0.17), strict=True):
        z0, z1, _ = map(lc.fringe, np.array(ref[key]["ports"]) / ref["unit"])
        angle = -np.angle(z1 / z0)
        d = np.diff(ref[key]["price"]).item() / ref["unit"]
        price.append(d)
        phase.append(angle)
        err = np.sqrt(2) * 0.0001
        assert 2 * np.arcsin(err / min(abs(z0), abs(z1))) < 0.0022
        diff = abs(np.angle(np.exp(1j * (angle - d)))) - 0.0022 - 0.0022
        assert 0 < diff < np.pi
        assert diff * (2 * np.pi - diff) / 4 > bound
    n, p = price
    # Test all common multipliers with |c|<=18.6 and all compatible lifts.
    assert (8 * np.pi / 2 + 4 * 172 / 108) / (p - 0.0022) < 18.6
    for positive, floor in ((True, 0.35), (False, 0.13)):
        radius = floor + 0.0022 + 18.6 * 0.0022
        # Outside +/-4 the winding alone forces a larger gap.
        assert 10 * np.pi - np.pi > 18.6 * max(price) + radius
        for i, j in product(range(-4, 5), repeat=2):
            rn, rp = phase + 2 * np.pi * np.array([i, j])
            lo = max(0 if positive else -18.6, (rn - radius) / n, (rp - radius) / p)
            hi = min(18.6, (rn + radius) / n, (rp + radius) / p)
            assert lo > hi
