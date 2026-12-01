import hashlib
import struct
import zlib

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.coupled.spin_test import archive


def three_owners():
    keys = np.array([[10, 20, 30, 50], [20, 10, 40, 60], [30, 40, 10, 50]], dtype=np.uint32)
    rows = np.full((3, 48), 255, dtype=np.uint8)
    rows[:, 1] = [1, 1, 2]
    rows[:, 2] = [2, 2, 0]
    rows[:, 7] = [3, 1, 2]
    rows[:, 22] = [1, 3, 2]
    rows[0, [3, 4, 23, 24, 29, 34, 35, 36, 47]] = [0, 18, 1, 30, 17, 9, 2, 1, 1]
    rows[1, [3, 4, 45, 46]] = [0, 24, 2, 1]
    rows[2, 38] = 17
    return keys, rows


def test_original_partner_and_distinct_receiver():
    keys, rows = three_owners()
    before, ledger = archive.count_panel(keys, rows)
    assert before[30, 17, 1, 2, 0].tolist() == [0, 0, 1, 0]
    assert before[30, 17, 1, 2, 1].tolist() == [0, 1, 0, 0]
    assert before.sum() == 2 and ledger["reporting_owners"] == 3
    assert ledger["held_copy_verified"] == ledger["receiver_copy_verified"] == 1
    assert ledger["destination_is_third"] == ledger["dispositions"]["passive_formed_partner"] == 1
    partial, ledger = archive.count_panel(keys[:1], rows[:1])
    np.testing.assert_array_equal(partial, before)
    assert ledger["held_copy_outside"] == ledger["receiver_copy_outside"] == 1


@pytest.mark.parametrize(("i", "j", "replacement", "message"), [
    (0, 4, 24, "Original partner preparation"),  # primary loads must reverse on the held side
    (1, 22, 4, "Original partner preparation"),  # unwilling endpoints cannot substitute as the held stock
    (1, 46, 0, "Original partner preparation"),
    (2, 38, 18, "Receiving stock or copy"),
    (0, 22, 7, "Unenrolled terminal spin bits"),
    (0, 7, 1, "Missing strict preparation or local enrollment"),
    (0, 34, 3, "Invalid detector setting"),
    (0, 36, 4, "Invalid detector setting"),
    (0, 47, 0, "Invalid original partner"),
])
def test_contradictory_bookings_and_copies_fail(i, j, replacement, message):
    keys, rows = three_owners()
    rows[i, j] = replacement
    with pytest.raises(ValueError, match=message):
        archive.count_panel(keys, rows)


def test_keyed_settings_detect_jointly_substituted_axes():
    keys, rows = three_owners()
    seed = 2026120113
    draw = lambda stream, n: int(archive.choices(seed, keys[:1, 0], stream, n)[0])
    rows[0, 29] = draw(32, 157)
    own, held = draw(52, 3), draw(53, 3)
    rows[0, 34], rows[1, 45] = own + 4 * held, held
    a, b = draw(54, 2), draw(56, 2)
    rows[0, 35], rows[0, 36], rows[2, 38] = a + 2, b, 16 + 2 * a + b
    assert archive.count_panel(keys, rows, seed)[1]["acquired_pairs"] == 1
    altered = (held + 1) % 3
    rows[0, 34], rows[1, 45] = own + 4 * altered, altered
    with pytest.raises(ValueError, match="disagrees with the source stream"):
        archive.count_panel(keys, rows, seed)


def test_source_rejects_a_conspiratorial_change_of_both_held_copies():
    keys, rows = three_owners()
    seed = 2026120113
    src = keys[:1, 0]
    draw = lambda stream, n: int(archive.choices(seed, src, stream, n)[0])
    trial, a, b = draw(32, 157), draw(52, 3), draw(53, 3)
    rows[0, 29], rows[0, 34], rows[1, 45] = trial, a + 4*b, b
    chart = archive.measured_chart()[0]
    j = []
    for arm in (0, 1):
        x = draw(54 + 2*arm, 2)
        p = (1 + chart[trial, arm, a, b])/2
        z = (int(archive.random_words(seed, src, 55 + 2*arm)[0]) >> 11) / 2**53
        j.append(x + 2*(x if z < p else 1-x))
    rows[0, 35:37] = j
    rows[1, 46] = (j[0] >> 1) + 2*(j[1] >> 1)
    rows[2, 38] = 16 + 2*(j[0]&1) + (j[1]&1)
    assert archive.count_panel(keys, rows, seed, chart=chart)[1]["native_parity_coins_verified"] == 2
    rows[0, 35] ^= 2
    rows[1, 46] ^= 1
    assert archive.count_panel(keys, rows, seed)[1]["held_copy_verified"] == 1
    with pytest.raises(ValueError, match="Original partner parity disagrees"):
        archive.count_panel(keys, rows, seed, chart=chart)


def test_unsigned_mouth_map_cannot_verify_the_signed_chart():
    keys, rows = three_owners()
    mouths = np.tile([0, 1, 2, 0, 1, 2], (3, 1)).astype(np.uint8)
    rows[0, 25:29] = 1
    import json
    catalog = json.loads((archive.HERE.parent / "gauge/atomic-rechart.json").read_text())
    maps = [item["map"] for item in catalog["port_maps_and_native_word_witnesses"]]
    identity = maps.index(list(range(12)))
    rows[0, 24] = 2 * identity
    assert archive.count_panel(keys, rows, mouths=mouths)[1]["two_endpoint_charts_reconstructed"] == 1
    # Identity and its inverse send a transported mouth to the same port.
    rows[0, 24] ^= 1
    with pytest.raises(ValueError, match="Signed chart disagrees"):
        archive.count_panel(keys, rows, mouths=mouths)


def test_scheduled_held_sign_ignores_an_independent_active_axis_override():
    # One booking on the released chart. Hold the source, parity variate and
    # held Z setting fixed while the active observer changes X to Y.
    seed = 2026120113
    source = np.array([0], dtype=np.uint64)
    trial, held = np.array([134]), np.array([2])
    assert archive.choices(seed, source, 32, 157).tolist() == [134]
    assert archive.choices(seed, source, 52, 3).tolist() == [0]
    assert archive.choices(seed, source, 53, 3).tolist() == [2]
    chart = archive.measured_chart()[0]
    variate = (int(archive.random_words(seed, source, 55)[0]) >> 11) / 2**53
    px, py = (1 + chart[134, 0, :2, 2]) / 2
    assert px < variate < py
    active = int(archive.scheduled_active(seed, source, 0)[0])
    rival = int(archive.scheduled_held(seed, source, chart, trial, 0, held)[0])
    assert (active, rival) == (1, 0)
    # Under Y the native equality draw succeeds, so the local active and
    # remote held bit are both one. The rival's held inputs are unchanged.
    assert archive.native_equal(chart, trial, 0, np.array([1]), held, variate).item()
    assert active != rival


def test_wrong_partner_control_orders_by_id_and_preserves_chart_and_axis():
    r = np.zeros((5, 48), dtype=np.uint8)
    r[:, 24] = [30, 30, 30, 31, 30]
    r[:, 34] = [5, 5, 5, 5, 10]
    r[:, 36] = [1, 2, 2, 2, 2]
    keys = np.array([3, 9, 4, 7, 2])
    result = archive.wrong_partner_idle(r, keys)
    assert result == {"pairs": 3, "original_equal": 0, "reassigned_equal": 2, "singleton": 2}
    perm = [3, 1, 4, 0, 2]
    assert archive.wrong_partner_idle(r[perm], keys[perm]) == result


def frame(index_key=10, extra=b""):
    keys, rows = three_owners()
    arr = np.zeros(3, dtype=archive.PACKED)
    arr["keys"], arr["receipt"] = keys, rows
    zipped = zlib.compress(arr.tobytes()) + extra
    offset = archive.HEADER.size + 12
    head = archive.HEADER.pack(b"JLAWFRM1", 4, 48, arr.itemsize, 10, len(arr))
    data = head + struct.pack(">I", index_key) + struct.pack("<II", offset, offset + len(zipped)) + zipped
    entry = dict(bytes=len(data), sha256=hashlib.sha256(data).hexdigest(),
                 count=3, frame_rows=10, min_key="0000000a", max_key="0000001e")
    return data, entry


def test_authenticated_frame_and_independent_corrupt_index():
    data, entry = frame()
    got, = archive.shard_frames(data, entry)
    np.testing.assert_array_equal(got["keys"], three_owners()[0])
    for parts, message in [(frame(12), "disagree with the index"), (frame(extra=b"x"), "trailing"),
                           ((data, {**entry, "sha256": "0"*64}), "digest")]:
        with pytest.raises(ValueError, match=message):
            list(archive.shard_frames(*parts))


@pytest.mark.parametrize(("region", "total"), [("level202", 122262), ("level13", 12831)])
def test_offline_tables_and_all_dispositions(region, total):
    counts, ledger = archive.load_counts(region)
    assert counts.shape == (120, 157, 3, 3, 2, 4)
    assert sum(ledger["dispositions"].values()) == ledger["reporting_owners"]
    assert ledger["dispositions"]["acquired"] == total + ledger["acquired_held_code"]
    assert ledger["destination_is_original"] + ledger["destination_is_third"] == total
    assert ledger["held_copy_verified"] + ledger["held_copy_outside"] == total
    assert ledger["receiver_copy_verified"] + ledger["receiver_copy_outside"] == total
    assert counts[30].sum() == counts.sum() == 2 * total
    for arm in ledger["known_schedule_control"].values():
        changes = list(arm["held_sign_changes_under_active_axis_shift"].values())
        assert arm["scheduled_joint_bytes_exact"] == total
        assert max(changes) <= arm["events_with_mixed_native_held_signs"] <= min(total, sum(changes))
