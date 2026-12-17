"""Check the contact path in every receiver's four World charts."""

from itertools import product

import numpy as np

from ..world.frames import frames
from . import cut_modes


def test_echo_neighbours_and_projected_bend():
    line = cut_modes.registration()["line_suffix"]
    names = [cut_modes.stress.BASE + site for site in line]
    expected = (
        [(0, 0, 0), (0, 0, 2), (-2, 0, 0)],
        [(0, 1, 0), (0, 1, 2), (-2, -1, 0)],
    )
    _, views = frames()
    assert {(chart, receiver) for chart, receiver, _ in views} == set(
        product(range(4), range(7))
    )
    for chart, _, view in views:
        steps = np.diff([view[name] for name in names], axis=0)
        np.testing.assert_array_equal(steps, expected[chart % 2])
        assert np.any(np.cross(steps[1], steps[2]))
