"""Check the aperture by real-space action and include the failed small detector."""

from math import exp

import numpy as np
import pytest

from ... import spatial
from ...read import intersects
from .. import T
from . import patch, returns as det


@pytest.mark.parametrize("width", (1, 128))
def test_square_in_position_space(width):
    a = np.zeros((width+4, width+4, 5))
    a[2:2+width, 2:2+width, 2] = 1/width
    d = a.copy()
    kinetic = 0.
    for axis in range(3):
        first = np.roll(a, 1, axis)
        last = np.roll(a, -1, axis)
        d += .75*a-.5*(first+last)+(np.roll(a, 2, axis)+np.roll(a, -2, axis))/8
        kinetic += np.sum((first-last)**2)/4
    price2 = T**2*(kinetic/8+np.sum(d**2)*(np.pi/16)**2)
    assert patch.second_moment(width) == pytest.approx(price2, rel=1e-12)

    indices = np.arange(patch.SIZE)
    wave = np.zeros(patch.SIZE)
    wave[43:43+width] = 1/np.sqrt(width)
    weight = abs(np.fft.fft(wave, norm="ortho"))**2
    np.testing.assert_allclose(patch.form(indices, width), weight, atol=1e-14, rtol=0)


def test_largest_return_and_null_detector():
    results = patch.run(raw=True)
    m = T*min(abs(np.linalg.eigvalsh(spatial.spatial(8, [0, 0, 0], spatial.SLOPE))))
    for bank in ("L", "R"):
        reading = results[bank+"128"]["report"]
        assert reading["agreement"] and all(reading["controls"])
        for axis in ("x", "y"):
            assert intersects(reading[axis], [m, m])
        assert "unresolved" in results[bank+"1"]["report"]
        for width in ("128", "1"):
            for trial in results[bank+width]["data"]:
                for state, data in trial.items():
                    lo, hi = data["cost"]
                    assert 0 < lo < hi < 512
                    n = sum(c for _, c in data["returns"])
                    assert data["idle"]+data["nonreturn"]+n == det.REPEATS
                    if width == "1":
                        assert data["expected_returns"] < 1e-5 and n == 0
                    elif state == "blocked":
                        assert data["expected_highest"] == 0
                    else:
                        assert exp(-data["expected_highest"]) < 1e-24
        assert results[bank+"128"]["data"][1]["blocked"]["returns"]


def test_endpoint_probabilities_and_unknown_preparations():
    assert det.cdf(-1) == 0 and det.cdf(1) == 1
    with pytest.raises(ValueError):
        patch.distribution({}, det.X, "wrong")
    with pytest.raises(ValueError):
        patch.destinations(3, -1)
