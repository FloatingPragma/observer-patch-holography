"""Regression tolerance for scaled probabilities, separate from experimental errors."""


def compare(actual, stored, rounded=(), key=""):
    """Allow a last-place rounding change only on the named numerical readings."""
    assert type(actual) is type(stored), key
    if isinstance(actual, dict):
        assert actual.keys() == stored.keys(), key
        for name, item in actual.items():
            compare(item, stored[name], rounded, name)
    elif isinstance(actual, list):
        for a, b in zip(actual, stored, strict=True):
            compare(a, b, rounded, key)
    elif type(actual) is int and key in rounded:
        assert abs(actual - stored) <= 1, (key, actual, stored)
    elif isinstance(actual, float):
        assert abs(actual - stored) <= 1.1e-10, (key, actual, stored)
    else:
        assert actual == stored, (key, actual, stored)
