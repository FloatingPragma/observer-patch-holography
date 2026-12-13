"""Check the observer comparisons on both guides using the recorded frequencies."""

import json
from pathlib import Path

import numpy as np

from . import mobile_charge as m


def receipt():
    return json.loads(Path(m.__file__).with_suffix(".json").read_text())


def reconstruct(values):
    a, b, c, d = np.array(values) / 1e9
    h = (a + b) / 2
    z = (c - h) - 1j * (d - h)
    return np.array([[a, z], [z.conjugate(), b]])


def test_native():
    d = receipt()
    m.verify(m.read(), d)
    assert d["split_factor"] == 3.5
    assert d["dimensions"] == dict(symmetric_P=4200, each_active=12600, each_split=2520)
    p, z, err, gap, ratio, keep = m.basis()
    assert min(gap) > 0.00003 and max(err / gap) < 0.001
    assert min(p) > 3.1239 and p[d["indices"][1]] < 3.205
    assert min(np.delete(p - 80 * ratio - 1e-8, d["indices"])) > 3.218
    assert abs(p[d["indices"][0]] - 3.1239624) < 1e-7


def test_measured_duration():
    d = receipt()
    for name, low, high in [("P", 3.069, 3.26), ("N", 2.977, 3.097)]:
        rows = d[name]
        for offset in range(4):
            price = np.zeros((2, 2), complex)
            for j, row in enumerate(rows[offset : offset + 4], offset):
                assert len(row["square"]) == 9
                assert len(row["odd"]) == len(d["layers"][j % 4])
                price += sum(map(reconstruct, row["square"])) / 108
                price += sum(map(reconstruct, row["odd"])) * np.pi / 2
            a, b = np.linalg.eigvalsh(price)
            assert low + 0.0001 < a <= b < high - 0.0001
            target = (
                np.array(d["prices"][:2]) / 1e9 if name == "P" else [3.006056, 3.068161]
            )
            np.testing.assert_allclose(
                price.diagonal().real, target, rtol=0, atol=0.000001
            )
    assert abs(d["external_P"] / 1e9 - 4 * 9 / 108) < 1e-9


def test_charge_and_identity():
    d = receipt()
    for panel in d["panels"]:

        def floor(key):
            return np.linalg.eigvalsh(reconstruct(panel[key]))[0]

        assert floor("tag") > 0.2841 and floor("straddle") > 0.0461
        for side in ("left", "right"):
            assert floor(side + "_tag") > 0.0911
            assert floor(side + "_core") > 0.0341
            assert floor(side + "_tag_core") > 0.0161
    for pair in d["paired"]:
        costs = [reconstruct(v) for v in pair["by_lower"]]
        assert min(np.linalg.eigvalsh(x)[0] for x in costs) > 0.00013
        assert np.linalg.eigvalsh(sum(costs))[0] > 0.0157
        assert np.linalg.eigvalsh(reconstruct(pair["core"]))[0] > 0.0033


def test_independent_profile():
    d = receipt()
    for name, total in (("N", 0), ("P", 1)):
        for reading in d[name]:
            profile = np.stack([reconstruct(x) for x in reading["shells"]])
            assert np.linalg.norm(profile.sum(axis=0) - total * np.eye(2)) < 1e-8
            a = np.linalg.eigvalsh(profile)
            assert a[0, 0] > 0.0819
            if name == "N":
                assert a[2, 1] < -0.2914 and a[3, 1] < -0.0154
                assert a[4, 0] > 0.1467 and a[5, 0] > 0.1357
                moment = np.einsum("i,ijk->jk", np.arange(6) ** 2, profile)
                assert np.linalg.eigvalsh(moment)[0] > 3.29
            else:
                assert a[2, 0] > -0.0296
    for panel in d["panels"]:
        for side in ("left", "right"):
            excess = (
                reconstruct(panel[side + "_tag"])
                - reconstruct(panel[side + "_layout"]) / 2
            )
            assert np.linalg.eigvalsh(excess)[0] > 0.0308
