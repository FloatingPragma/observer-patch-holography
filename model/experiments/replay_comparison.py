"""Compare calculation replays without treating platform roundoff as a changed record."""

import math


def check_replay(actual, archived, *, count_allowance=None, computed_tolerance=None):
    """Check the complete record. Counts are exact unless a sampled field is named."""

    def check(left, right, path):
        if isinstance(left, dict) and isinstance(right, dict):
            if left.keys() != right.keys():
                raise AssertionError(f"{path}: record keys differ")
            for key, value in left.items():
                check(value, right[key], (*path, key))
            return
        if isinstance(left, (tuple, list)) and isinstance(right, (tuple, list)):
            if len(left) != len(right):
                raise AssertionError(f"{path}: record lengths differ")
            for index, (value, saved) in enumerate(zip(left, right, strict=True)):
                check(value, saved, (*path, index))
            return
        if isinstance(left, float) and isinstance(right, float):
            atol = 1e-12 if computed_tolerance is None else computed_tolerance(path)
            if math.isfinite(left) and math.isfinite(right) and math.isclose(
                left, right, rel_tol=1e-12, abs_tol=atol
            ):
                return
        elif type(left) is int and type(right) is int and count_allowance:
            if abs(left - right) <= count_allowance(path):
                return
        elif left == right:
            return
        raise AssertionError(f"{path}: replay {left!r}, archive {right!r}")

    check(actual, archived, ())

