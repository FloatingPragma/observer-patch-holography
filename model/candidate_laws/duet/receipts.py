"""Compare structures and discrete readings exactly, computed probabilities up to rounding."""

from math import isclose


def same(actual, recorded):
    if isinstance(recorded, dict):
        return (
            isinstance(actual, dict)
            and actual.keys() == recorded.keys()
            and all(same(actual[k], v) for k, v in recorded.items())
        )
    if isinstance(recorded, list):
        return (
            isinstance(actual, list)
            and len(actual) == len(recorded)
            and all(same(x, y) for x, y in zip(actual, recorded, strict=True))
        )
    if isinstance(recorded, float):
        return isinstance(actual, float) and isclose(actual, recorded, rel_tol=1e-11, abs_tol=2e-12)
    return type(actual) is type(recorded) and actual == recorded
