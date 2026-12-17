"""Check the entire optical comparison without supplying a second-order metric."""

from math import log

import numpy as np

from . import focus as f


def test_source_inputs():
    bank = f.counts()
    for key, val in zip(
        ["ray_+1Y", "ray_-1Y", "mixture_+1Y", "mixture_-1Y"],
        [3.24, 0.04, 1, 1],
        strict=True,
    ):
        sample = bank[key]
        assert sample["q"][0] < val < sample["q"][2]
        assert sample["raw_sign_check"][0] < val < sample["raw_sign_check"][1]
        assert (sample["min_split"] > 0) == (key != "ray_-1Y")


def test_wronskian():
    # Both Jacobi fields use the forward parameter. The right vertex
    # has derivative +I in the reversed parameter.
    args = (0.37, 1.3)
    a, av = f.jacobi(0, 0.41, *args)
    b, bv = f.jacobi(0.8, 0.41, *args)
    c, _ = f.jacobi(0, 0.8, *args)
    p = av @ np.linalg.inv(a)
    q = -bv @ np.linalg.inv(b)
    assert np.linalg.eigvalsh(p + q).min() > 0
    assert np.linalg.norm(p @ q - q @ p) > 1e-3
    np.testing.assert_allclose(c, -b.T @ (p + q) @ a, atol=3e-12, rtol=0)


def test_nonlinear_comparison():
    for weyl in (0, 0.7):
        for x in (0.21, 0.5, 0.8):
            records = f.simulated(0.4, x, weyl)
            trial = f.compare(records)
            assert trial["excess"] > trial["bound"] > 0
            assert abs(trial["interior_clock"] - trial["interior_area"]) < 2e-13
            # A common unknown boost at P changes both local solid-angle
            # normalizations. The measured OP frequency ratio cancels it.
            for area, rate in records:
                rate[2] *= 2
                area[2] /= 4
            assert abs(f.compare(records)["excess"] - trial["excess"]) < 2e-13


def test_leading_coefficients():
    for split in (0.2, 0.5, 0.75):
        for strength in (0.004, -0.004):
            answer = f.compare(f.simulated(strength, split))
            w2 = (strength * f.LENGTH**2) ** 2
            assert abs(answer["w"] - strength * f.LENGTH**2) < 2e-14
            assert abs((1 - (answer["distance"] / f.LENGTH) ** 2) / w2 - 0.2) < 1e-6
            assert abs(answer["excess"] / w2 - split * (1 - split**3) / 6) < 1e-6


def test_conformal_only_control():
    # An unperturbed canonical metric plus field-dependent local rulers
    # passes the two-sign endpoint ratios but cannot focus.
    records = f.simulated(0)
    for sign, (area, rate) in zip((1, -1), records, strict=True):
        phi = sign * 0.4 * np.array([0, 0.2, 0.4, 0.8]) ** 2
        area *= np.exp(-phi[[1, 2, 3, 3]] / 2)
        rate *= np.exp(-phi / 4)
    trial = f.compare(records)
    assert abs(trial["interior_clock"] - trial["interior_area"]) < 2e-13
    assert abs(trial["excess"]) < 1e-13
    assert trial["bound"] > 8e-4
    assert abs(trial["bound"] - 0.048**2 / (4 * log(2))) < 2e-13
