"""Test the two calibration dates, held dates, shuffled copies and lost names."""

from itertools import combinations

import numpy as np
import pytest

from . import clock
from .frames import read


@pytest.fixture(scope="module")
def data():
    return clock.report()


def test_calibration_and_later_stops(data):
    assert data["listeners"] == [1557804864, 1557806464]
    previous = read("row_14/profile.json")
    assert data["manifest"] == previous["manifest"]
    for arm, rates, tv in (
        (
            "N",
            [0.266259526, 0.275728835, 0.275728835, 0.266259526],
            [0.021347522, 0.021347522],
        ),
        (
            "P",
            [0.170941086, 0.290203855, 0.169591786, 0.288158108],
            [0.006794249, 0.004759648],
        ),
    ):
        measured = np.asarray(data[arm]["rates"])
        np.testing.assert_allclose(measured[[0, 2]].ravel(), rates, atol=1e-9, rtol=0)
        np.testing.assert_allclose(data[arm]["tv"], tv, atol=1e-9, rtol=0)
        predicted = clock.forecast(measured[0], measured[2])
        np.testing.assert_allclose(
            measured, predicted + predicted[:1], atol=1e-11, rtol=0
        )
        # Independent count-two check from the sign experiment, retaining all bins.
        rate = sum(
            value
            for f, a, b, value, *_ in previous[arm]["bins"]
            if f == -1 and f + a + b == 1
        )
        assert abs(rate / previous["unit"] - measured[2, 1]) < 2e-9


def test_identification_and_controls(data):
    signatures = []
    for arm in ("N", "P"):
        rows = np.asarray(data[arm]["rates"])
        signatures.extend(rows[:4])
        assert np.max(np.ptp(data[arm]["shuffled"], axis=0)) < 1e-11
        # A single pair merges at least two dates.
        assert abs(rows[1, 0] - rows[2, 0]) < 1e-11
        assert abs(rows[0, 1] - rows[1, 1]) < 1e-11
    separation = min(np.max(abs(a - b)) for a, b in combinations(signatures, 2))
    assert separation > 0.001349 > 4 * 0.0003
    # Losing the order of the two names merges the two N reference dates.
    np.testing.assert_allclose(signatures[0][::-1], signatures[2], atol=1e-11, rtol=0)
