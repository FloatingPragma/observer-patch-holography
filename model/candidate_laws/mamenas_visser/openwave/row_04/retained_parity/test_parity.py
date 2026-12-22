"""Regression checks for the ordering of the address read and the range of symmetry."""

import numpy as np

from . import measure as m


def test_scalar_rotation_pointer_changes_the_exchange_sector():
    gates = m.symmetry.conversion(m.symmetry.rotations())
    u = m.symmetry.EYE[:, 6 * 3]
    data = {s: m.outcome(u, m.symmetry.EYE, gates, "common", s) for s in m.METHODS}
    assert data["record_address"][1, :, 3].sum() > 1e-3
    assert data["retained"][1, :, 3].sum() < 1e-24
    np.testing.assert_allclose(
        data["erase_read"].sum(axis=1), data["record_address"].sum(axis=1), atol=3e-13
    )
    np.testing.assert_allclose(
        data["erase_correct"].sum(axis=1), data["retained"].sum(axis=1), atol=3e-13
    )


def test_scalar_auxiliary_read_needs_more_than_positive_swap():
    from . import environment as e

    gates, projs = e.geometry()
    v = m.symmetry.EYE[:, 6 * 3]
    for name, odd in (("three", 1), ("five", 0)):
        bins = e.joint_read(v, m.symmetry.ORDERS[0], gates[name], projs)
        np.testing.assert_allclose(bins[1, 3, odd, 0], 0.5, atol=3e-13)
        assert bins[1, :, :, 1].sum() < 1e-23
