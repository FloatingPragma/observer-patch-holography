"""Verify the packed compiler against the original per-owner geometry."""

import numpy as np
import pytest

from . import fast


def test_full_patch_certificate():
    proof = fast.angular(fast.roots(), fast.CENTER, 14048)
    assert proof["center_minimum"] == 7037
    assert proof["ports"] == [[2, 8, 0], [1, 10, 3]]
    assert int(proof["minimum_score_gap"]).bit_length() - 1 - fast.C.BITS == -204
    for center, radius in [(fast.CENTER, 14049), (fast.CENTER + 1, 16)]:
        with pytest.raises(ValueError):
            fast.angular(fast.roots(), center, radius)


def test_original(tmp_path):
    """All sites on one small patch and the archive's 128-reference test."""
    cfg = fast.roots()
    out = tmp_path / "L202.npz"
    audit = fast.build(cfg, fast.CENTER, 16, out, 128)
    board = fast.native.Topology.load(out)
    assert audit["owners"] == 409 and audit["archived_certificates_compared"] == 128
    reference, _ = fast.native.build_topology(cfg, fast.CENTER, 16)
    assert board.owners == reference.owners
    for name in fast.native.ARRAYS[1:]:
        np.testing.assert_array_equal(getattr(reference, name), getattr(board, name))
    # A different rotation remains distinct, yet fails the signed label law.
    board.ports[120] = np.roll(board.ports[120], 1)
    with pytest.raises(ValueError, match="angular assignment"):
        fast.validate(board, audit["certificate"])
