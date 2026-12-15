"""Resolve seven mixed inputs without using the hidden neutral placement."""

import json
from math import log
import numpy as np
import pytest

from . import response_ranges as r, action_frame as frame


def test_calibrated_charge_reading():
    receipt = json.loads(r.OUT.read_bytes())
    actual = r.report()
    for f in ("0", "-1"):
        a = actual["fields"][f]
        assert abs(a["worst_gain"] - receipt["fields"][f]["worst_gain"]) < 1e-6
        for name, rho in r.ARMS.items():
            arm = a["arms"][name]
            expected = r.Q.T @ rho @ r.Q
            assert np.linalg.norm(arm["coordinates"] - r.coordinates(expected)) < 2e-10
            assert (
                abs(
                    arm["held_lower_4"]
                    - sum(arm["readers"][1][k] for k in (2, 3, 6, 7))
                )
                < 4e-10
            )
            assert arm == receipt["fields"][f]["arms"][name]
        a = a["arms"]
        assert abs(a["twinA"]["duration"] - a["twinB"]["duration"]) < 1e-10
        assert abs(a["centre"]["duration"] - 2 * a["diluted"]["duration"]) < 2e-10
        assert abs(a["centre"]["held_lower_4"] - a["diluted"]["held_lower_4"]) > 0.004
    assert actual["distances"] == receipt["distances"]
    assert np.allclose(frame.twins(), [r.ARMS["twinA"], r.ARMS["twinB"]])
    np.testing.assert_allclose(actual["distances"]["twinA_twinB"], [1.44, log(4), 1.44])
    assert actual["distances"]["centre_diluted"] == [0.0] * 3


def test_distance_is_invariant_under_nonunitary_filter():
    a, b = (r.Q.T @ r.ARMS[x] @ r.Q for x in ("phase", "twinA"))
    m = np.array([[1, 0.4j], [-0.2, 2.5]])
    x, d = r.distances(a, b)
    y, c = r.distances(3 * m @ a @ m.conj().T, 0.6 * m @ b @ m.conj().T)
    assert abs(x - y) > 0.05 and abs(d - c) < 1e-12
    with pytest.raises(ValueError):
        r.halfspace(np.diag([1.0, 0.0]))
    # Discarding a pilot distinction loses a coordinate even with exact counting.
    with pytest.raises(ValueError):
        r.infer(np.zeros((4, 8)), np.zeros(8), np.zeros(8))
