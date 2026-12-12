"""The rounding rule of model/conftest.py accepts rounding and nothing else."""

from model import conftest as rules


def test_rounding_is_accepted():
    assert rules._close({"a": [1.0, 99741008293647]}, {"a": [1.0 + 1e-12, 99741008293648]})
    assert rules._close(0.0708205, 0.0708206)
    assert rules._close(-1.4e-10, -3e-11)


def test_other_differences_are_not():
    assert not rules._close(0.12345, 0.12365)
    assert not rules._close(1.0, 1.1)
    assert not rules._close(3, 4)
    assert not rules._close(1, 1.0)
    assert not rules._close(True, 1)
    assert not rules._close("1dd96bc8", "b32189fd")
    assert not rules._close([1, 2], [1, 2, 3])
    assert not rules._close({"a": 1}, {"b": 1})
    assert not rules._close(10**400, 10**400 + 10**395)


def test_recording_never_raises():
    rules._record(10**400, 1.5)
    assert rules._last_comparison["rounding_only"] is False


def test_numpy_and_unittest_failures_are_recorded():
    import numpy as np
    import pytest
    import unittest

    with pytest.raises(AssertionError):
        np.testing.assert_array_equal(np.array([1500000000000]), np.array([1500000000001]))
    assert rules._last_comparison["rounding_only"] is True
    with pytest.raises(AssertionError):
        unittest.TestCase().assertEqual([1, 2], [1, 3], "message")
    assert rules._last_comparison["rounding_only"] is False
