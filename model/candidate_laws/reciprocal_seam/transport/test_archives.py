"""Tampered inputs and inconsistent copies must not enter the capacity census."""

import io
from pathlib import Path

import numpy as np
import pytest

from .archives import PINS, SPHERE_FILES, _decode_selected, _material, load_sphere


def test_sphere_is_bound_to_the_level_pin(monkeypatch):
    size, _ = PINS[SPHERE_FILES[1]]
    monkeypatch.setattr(Path, "read_bytes", lambda self: bytes(size))
    with pytest.raises(ValueError, match="SHA-256"):
        load_sphere(Path("runs"), 1)


def tetrahedron():
    neighbors = np.asarray([[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]], dtype="<u4")
    reverse = np.asarray([[list(neighbors[peer]).index(owner) for peer in row]
                          for owner, row in enumerate(neighbors)], dtype="u1")
    rows = np.zeros((4, 48), dtype="u1")
    rows[:, 0] = 1
    rows[:, 4:7] = 5  # two matching single-load readings at each gateway
    rows[:, 7] = 7
    rows[:, 8:14] = np.asarray([[1, 2, 3], [1, 4, 5], [2, 4, 6], [3, 5, 6]],
                               dtype="<u2").view("u1")
    return neighbors, reverse, rows


def test_reciprocal_pair_and_distinct_depths():
    neighbors, reverse, rows = tetrahedron()
    peers, loads = _material(neighbors, reverse, rows)
    np.testing.assert_array_equal(peers, neighbors)
    np.testing.assert_array_equal(loads, [1] * 4)
    rows[0, 4] ^= 4
    with pytest.raises(ValueError, match="sharp readings"):
        _material(neighbors, reverse, rows)
    rows[0, 4] ^= 4
    rows[0, 7] ^= 1
    with pytest.raises(ValueError, match="Enrollment"):
        _material(neighbors, reverse, rows)
    rows[0, 7] ^= 1
    reverse[0, 0] = 2
    with pytest.raises(ValueError, match="reciprocal"):
        _material(neighbors, reverse, rows)


def test_closed_gateway_report_must_agree_at_both_ends():
    neighbors, reverse, rows = tetrahedron()
    rows[:2, 4] = 3 * 16 + 5
    rows[0, 7] = 6
    rows[:2, 8:10] = 0
    peers, _ = _material(neighbors, reverse, rows)
    assert peers[0, 0] == peers[1, 0] == -1
    rows[1, 4] ^= 4
    with pytest.raises(ValueError, match="closed-gateway"):
        _material(neighbors, reverse, rows)


def selected_inputs():
    archive = {
        "offset_delta": np.asarray([10, 5, 2, 3], dtype="<u8"),
        "version_delta": np.asarray([1, 1, -2, 1], dtype="<i4"),
        "port_and_load": np.asarray([2, 1, 13, 4], dtype="u1"),
    }
    # Native IDs above uint64 use a decimal base and sorted uint64 offsets.
    address_base = 2**350
    info = {
        "origin_count": 4,
        "last_exact_version": 2,
        "closure_certified": False,
        "first_halo_version": 3,
        "key_offset_base": str(address_base),
        "observer_native_address": str(address_base + 17),
        "supplier_offsets_by_native_slot": [10, 20, None],
        "load_counts": [1, 2, 1],
        "ingress_counts_slots_0_1_2_self": [2, 1, 0, 1],
    }
    return archive, info


def packed(archive):
    buffer = io.BytesIO()
    np.savez(buffer, **archive)
    buffer.seek(0)
    return buffer


def test_decode_selected_prefix():
    archive, info = selected_inputs()
    offsets, versions, slots, loads = _decode_selected(packed(archive), info)
    assert offsets.tolist() == [10, 15, 17, 20]
    assert versions.tolist() == [1, 2, 0, 1]
    assert slots.tolist() == [0, 0, 3, 1]
    assert loads.tolist() == [2, 1, 1, 0]


@pytest.mark.parametrize(("field", "value", "error"), [
    ("seal_version", 3, "boundary"),
    ("first_halo_version", 4, "boundary"),
    ("supplier_offsets_by_native_slot", [15, 20, None], "supplier"),
    ("key_offset_base", "0", "local origin"),
    ("load_counts", [0, 2, 2], "census"),
])
def test_selected_prefix_rejects_wrong_metadata(field, value, error):
    archive, info = selected_inputs()
    info[field] = value
    with pytest.raises(ValueError, match=error):
        _decode_selected(packed(archive), info)


def test_selected_journal_rejects_repeated_origin():
    archive, info = selected_inputs()
    archive["offset_delta"][1] = 0
    with pytest.raises(ValueError, match="unique"):
        _decode_selected(packed(archive), info)
