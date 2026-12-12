"""Independent oscillator propagation, clock intervals and controls."""

from fractions import Fraction as F
import json
from math import acos, log, sin, sqrt

import numpy as np
import pytest
from scipy.linalg import expm

from . import read


SAVED = json.loads((read.HERE / "record.json").read_bytes())


def test_ratio_from_raw_count_corners():
    assert read.record() == SAVED
    base = json.loads(read.catalogue.SOURCE.read_bytes())
    trials = base["trials_per_setting"]
    err = sqrt(log(20 / 0.01) / (2 * trials))
    for ex, row in zip(base["examples"], SAVED["pairs"], strict=True):
        a, b = [n / trials for n in ex["counts"][:2]]
        t = acos(F(row["cosine"]))
        w1, w2 = map(F, row["work"])
        lo, hi = row["clock_ratio_bounds"]
        for i in (-1, 1):
            for j in (-1, 1):
                v = 1 - 2 * (a + i * err)
                h = acos((1 - 2 * (b + j * err)) / v) / abs(w1 - w2)
                assert lo < -t * log(v) / ((w1 + w2) * h) < hi
        assert lo < t / sin(t) < hi
    assert 1.018 < SAVED["ratio_of_ratios"][0] < SAVED["ratio_of_ratios"][1] < 1.028


def arms(lam, excitation=0):
    """Occupation basis. Full interference probabilities, without replacing the field."""
    theta = acos(1 - lam / 18)
    gap = 3 * sin(theta)
    a = sqrt(lam / (2 * gap))
    z = -3 / sqrt(2 * 18 * lam * 2 * gap)
    number = np.arange(64)
    down = np.diag(np.sqrt(number[1:]), 1)
    gen = down.T - down
    psi = expm(z * gen)[:, excitation]
    tour = expm(a * gen)
    for n in (1, 2):
        u = np.exp(-1j * theta * n * number)
        rows = []
        for d in (tour, tour.T):
            early = u * (d @ psi)
            late = d @ (u * psi)
            readings = []
            for ref in (1, 1j):
                plus, minus = [
                    np.linalg.norm((early + j * ref * late) / 2) ** 2 for j in (1, -1)
                ]
                assert abs(plus + minus - 1) < 1e-13
                readings.append(plus)
            rows.append(readings)
        yield rows


@pytest.mark.parametrize("lam,index", [(7, 0), (6, 1)])
def test_charged_signs_and_blank(lam, index):
    row = SAVED["pairs"][index]
    clicks = list(arms(lam))
    np.testing.assert_allclose(clicks, row["positive_ports"], rtol=0, atol=1e-12)
    first, held = map(read.product, clicks)
    decoded = read.decode(first, lam)
    assert abs(complex(*decoded["held_product"]) - held) < 1e-12
    # A matched excited input preserves both phases but changes the contrast.
    excited = list(map(read.product, arms(lam, 1)))
    np.testing.assert_allclose(
        np.angle(excited), np.angle([first, held]), rtol=0, atol=1e-12
    )
    wrong = read.decode(excited[0], lam)
    assert abs(wrong["step"] - decoded["step"]) < 1e-12
    assert abs(wrong["radius"] - decoded["radius"]) > 0.25
    assert abs(complex(*wrong["held_product"]) - excited[1]) > 0.05


def test_step_control_and_dephasing():
    h = F(1, 4)
    g = read.predict(7, [3, 4], 1, h)
    decoded = read.decode(g[0] * g[1], 7)
    assert abs(decoded["step"] - h) < 1e-12
    assert abs(decoded["radius"] ** 2 - 7 * h**2 / 4) < 1e-12
    with pytest.raises(ValueError):
        read.decode(read.product([[0.5, 0.5], [0.5, 0.5]]), 7)
