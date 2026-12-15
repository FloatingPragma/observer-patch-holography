"""Check the stop reader against two independent static experiments."""

import numpy as np
import pytest
from scipy.sparse import csc_matrix

from . import loops, pulse, recoil


def test_interval_elimination_needs_resolved_pivots():
    m = csc_matrix([[-2, 1, 0], [1, 3, 1], [0, 1, 2]])
    for order in ([0, 1, 2], [1, 2, 0], [2, 1, 0]):
        assert pulse.inertia(m, order) == 1
        assert pulse.inertia(-m, order) == 2
    with pytest.raises(ValueError):
        pulse.inertia(m, [0, 0, 2])
    with pytest.raises(ValueError):
        pulse.inertia(csc_matrix([[0, 1], [1, 0]]), [0, 1])


def test_local_pulse_and_held_same_link_work():
    output = pulse.run()
    assert output["window"] == 1016
    assert .00033 < output["bias_bound"] < .000335
    assert set(np.array(output["first"]).ravel()) == {2, 3, 4}
    static = loops.run()
    targets = np.array(static["adjacent"], dtype=float)*18/static["divisor"]
    observed = np.asarray(output["cross"]).ravel()
    assert np.min(np.abs(targets)) > .00124
    assert np.max(abs(observed[:, None]-targets)) < 1e-9
    # Match the same-link data to the actual local transfers.
    for price, row in zip(output["excess"], recoil.run()["records"], strict=True):
        assert abs(price-row["forecast"]) < 1e-10
        assert max(abs(price-x) for x in row["measured"]) < 1e-8
