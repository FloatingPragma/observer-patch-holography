"""Check the signed prediction at interval corners and two controls."""

import json
from itertools import product
from math import cos, pi, sin, sqrt

import pytest

from . import sky_frame as sf
from .registration import HERE


def test_common_direction_and_boundary_rays():
    predicted = sf.make()
    assert predicted == json.loads((HERE / "sky_frame.json").read_bytes())
    coords = json.loads(sf.OUT.read_bytes())["homes"]
    for name, home in predicted["homes"].items():
        side = home["normal_towards_T"]
        assert home["relative_sign"] == 1 and home["flip_W"] == -1
        for q, report in home["predictions"].items():
            assert report["normalized_signal"] == [0.61, 1.1]
            pos = coords[name]["coordinates"][q]
            for x, y, z in product(*pos):
                for b in (0, 0.1):
                    # Sweep the exact worst and best azimuths.
                    for k, c, delay in product((2.9, 3.1), (-1, 1), (-0.1, 0.1)):
                        for orientation in (-1, 1):
                            dot = side * orientation * z * sqrt(
                                1 - b * b
                            ) + c * b * sqrt(x * x + y * y)
                            phase = k * dot + delay
                            assert (
                                orientation * sin(phase)
                                >= report["aligned_minimum"]
                                > 0.71
                            )
                            assert orientation * sin(phase) - 0.1 > 0.61
                            assert abs(cos(phase - pi / 2) - sin(phase)) < 1e-14


def test_calibration_necessary():
    # No phase lock permits either sign at the same coordinates.
    assert sin(3 * 0.5257) > 0 and sin(3 * 0.5257 + pi) < 0
    # An unbounded contribution outside the cap can cancel the reading.
    assert sin(3 * 0.5257) - 1 < 0
    with pytest.raises(AssertionError):
        sf.predict([[0, 0], [0, 0], [-0.53, 0.53]], 1)
    assert sf.predict([[0, 0], [0, 0], [-0.5257, -0.5257]], 1)["normalized_signal"] == [
        -1.1,
        -0.61,
    ]
