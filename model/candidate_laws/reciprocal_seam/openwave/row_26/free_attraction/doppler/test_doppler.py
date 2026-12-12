"""Independent checks of the lattice signals and the observed finite beat secants."""

import json
from math import asin, sin, sqrt, tau
from pathlib import Path

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_26.free_attraction.doppler.polarization import (
    incoming,
)
from model.candidate_laws.reciprocal_seam.openwave.row_26.free_attraction.doppler.receiver import (
    GAIN,
)


def test_full_lattice():
    # Direct 2D periodic arrays and staggered updates, with no angular
    # address quotient. Use the observed unit circulation convention.
    n = 128
    m, k = np.indices((n, n))
    for p, q in [(5, 5), (0, -6), (-7, 0)]:
        records, _ = incoming(n, p, q)
        pattern = np.exp(1j * tau * ((m * p + k * q) % n) / n)
        f = 3 * (np.rint(GAIN * pattern.real) + 1j * np.rint(GAIN * pattern.imag))
        b = np.zeros_like(f)
        for t, report in enumerate(records):
            edges = np.array([f[0, 0], f[-1, 1], f[0, 1]])
            np.testing.assert_allclose(report[0], edges - np.roll(edges, -1), atol=0.01)
            curl = -6 * f
            for i, j in [(1, 0), (0, 1), (1, -1)]:
                curl += np.roll(f, (i, j), axis=(0, 1))
                curl += np.roll(f, (-i, -j), axis=(0, 1))
            b = b + curl / 3
            f = f + b / 3
        assert t > 5


def symbol(n, p, q):
    # Stationary temporal frequency from the regular Fourier symbol.
    return 2 * asin(sqrt(sum(sin((tau / (2 * n)) * i) ** 2 for i in (p, q, p - q))) / 3)


def forecast(n, frame):
    x, y = frame["center"]
    if frame["direction"] == "radial":
        step = 1
        bearing = (1, -0.5, -0.5)

        def mode(j):
            return symbol(n, x + j - y, x + j + y)

        rest = mode(-x)
        frequency = x
    elif frame["direction"] == "transverse":
        step = sqrt(3)
        bearing = (0, -sqrt(3) / 2, sqrt(3) / 2)

        def mode(j):
            return symbol(n, x - y - j, x + y + j)

        rest = mode(-y)
        frequency = y * step
    else:
        step = sqrt(3)
        bearing = (sqrt(3) / 2, 0, -sqrt(3) / 2)

        def mode(j):
            return symbol(n, 2 * (x + j), x + j + y)

        rest = mode(-x)
        frequency = x * step
    slope = (mode(1) - mode(-1)) / (2 * step)
    return slope, (mode(0) - slope * frequency) / rest, np.array(bearing)


def test_exact_dispersion_against_readings():
    data = json.loads(Path(__file__).with_name("measurements.json").read_text())
    for page in data["pages"]:
        n = page["period"]
        for frame in page["frames"]:
            slope, lapse, projection = forecast(n, frame)
            beta = slope / symbol(n, 1, 1)
            assert frame["speed"] == pytest.approx(beta, abs=1e-6)
            assert frame["rate"] == pytest.approx(lapse, abs=1e-6)
            for label, key in [
                ("frequencies", "polarized"),
                ("held", "polarized_held"),
            ]:
                scale = np.array([f / symbol(n, f, f) for f in data[label]])
                for j, sign in enumerate((1, -1)):
                    signals = (1 - sign * slope * scale * projection) / lapse
                    expected = [0, signals[0] * signals[2], signals[0] * signals[1]]
                    np.testing.assert_allclose(
                        frame[key]["mask_gains"][j], expected, atol=1e-5, rtol=0
                    )
            assert frame["polarized"]["gains"][1] == pytest.approx(1, abs=1e-5)


def test_reversal_really_changes_the_inference():
    data = json.loads(Path(__file__).with_name("measurements.json").read_text())
    for frame in data["pages"][-1]["frames"]:
        expected = {"radial": 0.5, "transverse": 0, "oblique": 0.375}[
            frame["direction"]
        ]
        assert abs(frame["polarized"]["pressure"] + expected) < 0.002
        assert abs(frame["one_reversed"]["pressure"] - expected) < 0.002
