"""Compare serialized records, allowing rounding of real detector results only."""


def check_readings(actual, expected, tolerance=2e-10):
    assert type(actual) is type(expected)
    if isinstance(expected, dict):
        assert actual.keys() == expected.keys()
        for k, v in expected.items():
            check_readings(actual[k], v, tolerance)
    elif isinstance(expected, list):
        for a, b in zip(actual, expected, strict=True):
            check_readings(a, b, tolerance)
    elif isinstance(expected, float):
        assert abs(actual - expected) <= tolerance, (actual, expected)
    else:
        assert actual == expected
