"""Compare derived readings across numerical libraries. Keep discrete results exact."""

import math


def check_readings(actual, expected):
    if isinstance(expected, dict):
        assert actual.keys() == expected.keys()
        for key in expected:
            check_readings(actual[key], expected[key])
    elif isinstance(expected, list):
        for left, right in zip(actual, expected, strict=True):
            check_readings(left, right)
    elif isinstance(expected, float):
        assert math.isfinite(actual) and math.isclose(
            actual, expected, abs_tol=1e-10, rel_tol=1e-9
        ), (actual, expected)
    else:
        assert actual == expected, (actual, expected)
