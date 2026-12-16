"""Position, the two simultaneous prices, and a phase-sensitive control."""

import json
from itertools import product
from fractions import Fraction

import numpy as np

from . import quiet_price as q


def test_price_masks_and_deposited_observables():
    frozen = json.loads(q.OUT.read_text())
    expected = {
        "mean": (1 / 256, 2),
        "joint": (3 / 3328, 4),
        "wrong_phase": (5 / 3328, 2),
        "longer": (15 / 77056, 5),
    }
    for row in frozen["records"]:
        name = row["panel"]
        gain, quiet = expected[name]
        base, d = q.calibration(q.PANELS[name])
        for key, z in zip(("base", "gain"), (base, d), strict=True):
            np.testing.assert_allclose(row[key], z, atol=3e-14, rtol=0)
        np.testing.assert_allclose(d[:3, :5], 0, atol=1e-14)
        np.testing.assert_allclose(d[3, :5], [0, -gain, gain, 0, 0], atol=1e-14)
        np.testing.assert_allclose(d[:quiet, 5:8], 0, atol=1e-14)
        assert abs(d[quiet, 7]) > 1e-4
        if name == "mean":
            np.testing.assert_allclose(d[:4, 5:7], 0, atol=1e-14)
        if name == "longer":
            assert abs(d[5, 7] - 11 * gain / 4) < 1e-14
        for i, j in product((-1, 1), repeat=2):
            for bit in (-1, 1):
                x, y, z = (base + bit * d)[:, 5:8].T
                assert min((1 + i * x + j * y + i * j * z) / 4) > -3e-14
        for case in row["tests"]:
            r = q.taps.run(case["radius"], case["cosine"], case["shift"])
            assert abs(case["home_rate"] - (base[3, 2] + r["parity"] * gain)) < 1e-14


def test_current_predicts_crossing_and_copying_kills_it():
    for panel in q.PANELS.values():
        base, d = q.calibration(panel)
        for phase in (base, d):
            before = phase[2, :5]
            after = phase[3, :5]
            # Fresh charge and current reports. The intervening 34 turn
            # preserves the right side of this cut.
            dephased = (before[1] + before[2]) / 2
            assert abs(after[2] - dephased - phase[3, 8] / 2) < 1e-14
            assert abs(after[1] - dephased + phase[3, 8] / 2) < 1e-14
        np.testing.assert_allclose(d[:3, 8:], 0, atol=1e-14)
        assert abs(d[3, 9]) < 1e-14


def test_real_control_with_exact_numerators():
    # Check all four contrasts of the two short witnesses, in units 1/1024.
    # Columns are third product, fourth first sign, fourth product, home.
    table = {
        "ZZZZ": (128, 8, 48, 8),
        "WWZZ": (96, 24, 32, 8),
        "UUVV": (96, 8, 32, 8),
        "UUVX": (32, 0, -16, 4),
        "DZDZ": (44, 4, 18, 2),
    }
    for key, nums in table.items():
        d = q.readings(key)[1]
        got = [d[2, 7], d[3, 5], d[3, 7], d[3, 2]]
        np.testing.assert_allclose(got, np.array(nums) / 1024, atol=1e-14)

    def sums(name):
        draws = q.PANELS[name]
        norm = 1024 * sum(abs(n) for n, _ in draws)
        return [
            sum(Fraction(n * table[k][j], norm) for n, k in draws) for j in range(4)
        ]

    assert sums("joint") == [0, 0, 0, Fraction(3, 3328)]
    assert sums("mean")[1:4:2] == [0, Fraction(1, 256)]
