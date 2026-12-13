"""Check the full-space price, sign, phase and restored charge comparison."""

from pathlib import Path
import json

import numpy as np

from . import nine_native as nn

NATIVE = json.loads(Path(nn.__file__).with_suffix(".json").read_bytes())
METER = json.loads(Path(nn.n.__file__).with_suffix(".json").read_bytes())
UNIT = NATIVE["unit"]


def test_full():
    nn.verify(nn.read(), NATIVE)
    assert NATIVE["words"] == 113400 and UNIT == 10**9
    np.testing.assert_allclose(
        NATIVE["terminal_L"], METER["ports"]["terminal_L"], atol=1, rtol=0
    )
    for i, label in enumerate(("N", "P")):
        column = METER[label]
        for prefix, k in (("", i), ("symmetric_", i + 2)):
            assert abs(column[prefix + "duration"][0] - NATIVE["duration"][k]) <= 1
            assert abs(column[prefix + "phase"] - NATIVE["phase"][k]) <= 1
        for stop, row in zip(NATIVE["stops"], column["stops"], strict=True):
            for key in ("profile", "square", "odd"):
                np.testing.assert_allclose(stop[key][i], row[key], atol=1, rtol=0)
            changed = UNIT - stop["restored"][1 + i][i]
            assert abs(changed - row["changed_charge"]) <= 1


def test_reconstruct_duration():
    value = np.zeros(4)
    for row in NATIVE["stops"]:
        value += np.array(row["square"]).sum(axis=1) / 108
        value += np.pi / 2 * np.array(row["odd"]).sum(axis=1)
    np.testing.assert_allclose(value, NATIVE["duration"], atol=8, rtol=0)
    assert NATIVE["phase"][0] < NATIVE["phase"][1]
    assert NATIVE["duration"][0] > NATIVE["duration"][1]


def test_endpoint_from_preceding_moments():
    shift = np.array([1, 0, 9])
    for i in range(4):
        charge = 3 * (i % 2)
        row = NATIVE["stops"][2]
        mu = 3 * row["profile"][i][8] / UNIT
        nu = row["square"][i][7] / UNIT - charge**2 + 2 * charge * mu
        c, lower = (nu + 3 * mu) / 4, (nu - mu) / 12
        g = np.pi / 4
        w = np.hypot(g, (shift - charge**2) / 216)
        rates = np.array([c, 1 - c - lower, lower]) * (g * np.sin(w) / w) ** 2
        k = 1 + i % 2
        rates[k] = 0
        rates[k] = 1 - rates.sum()
        np.testing.assert_allclose(
            rates, np.array(row["restored"])[:, i] / UNIT, atol=4e-9, rtol=0
        )
    assert min(row["restored"][0][:2]) / UNIT - 7 * 1e-5 > 0.390
