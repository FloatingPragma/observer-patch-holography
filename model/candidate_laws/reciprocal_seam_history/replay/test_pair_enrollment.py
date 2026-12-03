import json
import zlib
from hashlib import sha256

import numpy as np
import pytest

from . import HERE, audit_records, generate, observer_record, topology
from .pair_enrollment import enroll, measurements
from . import pair_enrollment, shard_pairs


# Released kernel, complete level-0 sphere, seed 20261205. This small regression
# case was chosen to exercise both strict formation and a repeat refusal.
ROWS = bytes.fromhex(
    "789c3d50bb6dc33010bdf76cd17017720293a08b74a1ba94345ca48c54b8a7379067f0000e900502649600d9206d2651"
    "4e62e4abc8877bbf5bc9cde7029f011018118dec8770eaf08c794827b81e77e511b922233c60068f6e7a4c2374c48fc"
    "da93db859061b6ed7f84828d6df59d1e0da8773aa3aba456ff0d507aa0ef9ef45b9a55c5c38a9a8fec75524de14b9eb1"
    "846cabef89c17f711cee0a53f87f6c0eade704bfcaa91b254b9f612f97e955dcf50779445d18443d21e4baf4633dbc1a"
    "68a4cee8d364db6b3a9269cbd3e5d7b797a38923227f46b79b7ddc492e5865890aabc61fc030ef33126"
)


@pytest.fixture
def pilot_rows():
    raw = zlib.decompress(ROWS)
    assert sha256(raw).hexdigest() == "e9c6fd1dbce6eb7209d370b9550cc09bf80b106f199aca938b573e0605d7397a"
    rows = np.frombuffer(raw, dtype=np.uint8).reshape(20, 18)
    arrays = topology(0, json.loads((HERE / "pilot.json").read_text())["native_root"])
    return rows, arrays


@pytest.fixture
def bank(pilot_rows):
    rows, arrays = pilot_rows
    return lambda owner, cut: observer_record(owner, cut, rows, arrays)


def test_full_denominator_before_opening_the_axes(bank):
    seen = []

    def prefix(owner, cut):
        seen.append((owner, cut))
        assert cut == 10
        return bank(owner, cut)

    counts, pairs = enroll(prefix, 20)
    assert seen == [(i, 10) for i in range(20)]
    assert counts == {"quiet": 28, "strict": 1, "entry refused": 1}
    assert pairs[0].routes == ((8, 3, 4, 7), (17, 7, 16, 11))
    assert pairs[0].destinations == (7, 11)
    for route, load in zip(pairs[0].routes, pairs[0].loads, strict=True):
        events = bank(route[0], 10)["timeline"]
        [strict] = [e for e in events if e["event"] == "repeat completion" and e["outcome"] == "strict"]
        assert strict["local_material_load_before_service"] == load
    result = measurements(bank, pairs)
    assert result["enrolled_pairs"] == 1
    assert result["outcomes"] == {"weak pair": 1}
    assert result["opposite"] == dict.fromkeys("XYZ", 1)
    [event] = result["events"]
    assert event["flight_loads"] == [[1, 1, 1], [1, 1, 1]]
    left, right = event["separate_X_Y_Z_results"]
    assert all(x == -y for x, y in zip(left, right, strict=True))


def test_pilot_roster_can_be_formed_with_every_terminal_record_destroyed(monkeypatch, pilot_rows):
    rows, arrays = pilot_rows
    expected = pair_enrollment.enroll_rows(rows, arrays)
    unreadable = rows.copy()
    unreadable[:, 12:17] = 255  # cuts 11–14: three flight steps, analyzer and sector
    monkeypatch.setattr(pair_enrollment, "generate", lambda *args: (unreadable, arrays, {}))
    assert pair_enrollment.pilot_roster() == expected


def test_pilot_runner_retains_a_wrong_sign_before_reporting_deposit_mismatch(monkeypatch, pilot_rows):
    rows, arrays = pilot_rows
    wrong = rows.copy()
    wrong[7, 15] ^= 1
    monkeypatch.setattr(pair_enrollment, "generate", lambda *args: (wrong, arrays, {}))
    _, pairs, result = pair_enrollment.pilot()
    assert len(pairs) == result["enrolled_pairs"] == 1
    assert list(result["opposite"].values()) == [0, 1, 1]
    assert not result["deposited_run_reproduced"]


@pytest.mark.parametrize("damage", ["partner", "strict_receipt", "refusal", "matching_order", "future",
                                    "primary_witness", "early_analyzer"])
def test_corrupt_enrollment_fails(bank, damage):
    def read(owner, cut):
        record = bank(owner, cut)
        if owner == 8 and damage == "partner":
            record["gateways"][0]["peer_port"] += 1
        for item in record["timeline"]:
            if owner == 8 and damage == "primary_witness" and item["event"] == "primary completion":
                item["receipt_acknowledged"] = False
            if item["event"] != "repeat completion":
                continue
            if damage == "refusal" and item["outcome"] == "entry refused":
                item["outcome"] = "strict"
            if owner == 8 and item["outcome"] == "strict":
                if damage == "strict_receipt":
                    item["own_receipt_load_after_echo"] = 0
                elif damage == "matching_order":
                    item["cut"] = 9 if item["cut"] != 9 else 8
        if owner == 0 and damage == "future":
            record["timeline"].append({"event": "terminal sector read", "cut": 14})
        if owner == 0 and damage == "early_analyzer":
            record["timeline"].append({"event": "terminal sector read", "cut": 10})
        return record

    with pytest.raises(ValueError):
        enroll(read, 20)


@pytest.mark.parametrize(("damage", "category", "opposite"), [
    ("flight", "failed flight", [0, 0, 0]),
    ("sector", "other terminal sector", [0, 0, 0]),
    ("axis", "weak pair", [0, 1, 1]),
])
def test_terminal_failures_stay_in_the_original_denominator(bank, damage, category, opposite):
    _, pairs = enroll(bank, 20)

    def read(owner, cut):
        record = bank(owner, cut)
        for event in record["timeline"]:
            if owner == 3 and event["cut"] == 11 and damage == "flight":
                event["local_material_load_after_arrival"] = 0
            if owner == 7 and event["cut"] == 14:
                if damage == "sector":
                    event["sector"] = "colour"
                    del event["terminal_calibrated_axis_results_on_separate_copies"]
                if damage == "axis":
                    event["terminal_calibrated_axis_results_on_separate_copies"]["X"] *= -1
        return record

    result = measurements(read, pairs)
    assert result["enrolled_pairs"] == 1
    assert result["outcomes"] == {category: 1}
    assert list(result["opposite"].values()) == opposite
    assert len(result["events"]) == 1
    if damage == "flight":
        assert result["events"][0]["flight_loads"][0][0] == 0
        assert result["events"][0]["terminal_sectors"] == ["weak", "weak"]


def test_readdressing_an_arrival_fails(bank):
    _, pairs = enroll(bank, 20)

    def read(owner, cut):
        record = bank(owner, cut)
        if owner == 3 and cut == 11:
            for entry in record["timeline"]:
                if entry["cut"] == 11:
                    entry["slot"] = 3
        return record

    with pytest.raises(ValueError, match="misaddressed"):
        measurements(read, pairs)


def test_shard_coverage_uses_topology_before_reading_terminal_axes(pilot_rows):
    rows, (adjacent, back, ports, _) = pilot_rows
    keys = np.column_stack((np.arange(len(rows)), adjacent))
    data = (keys, ports, ports[adjacent, back], rows)
    complete = shard_pairs.audit(*data, 0, len(rows))
    assert complete["lower_end_quiet_strict_refused"] == [28, 1, 1]
    assert complete["matched_opposite_X_Y_Z"] == [1, 1, 1]
    assert complete["shuffled_eligible"] == 0
    for missing, cause in ((11, "missing_flight_or_terminal"), (17, "missing_formation_partner")):
        keep = np.arange(len(rows)) != missing
        censored = shard_pairs.audit(*(column[keep] for column in data), 0, sum(keep))
        assert censored["lower_end_quiet_strict_refused"][1] == 1
        assert censored[cause] == 1
        assert censored["traced"] == 0
    wrong = rows.copy()
    wrong[11, 16] = 0
    with pytest.raises(ValueError, match="weak terminal"):
        shard_pairs.audit(*data[:3], wrong, 0, len(rows))
    wrong[11, 15] = 255
    changed = shard_pairs.audit(*data[:3], wrong, 0, len(rows))
    assert changed["traced_outcomes"]["other terminal sector"] == changed["traced"] == 1
    assert changed["matched_opposite_X_Y_Z"] == [0, 0, 0]
    wrong = rows.copy()
    wrong[3, 12] = 0
    changed = shard_pairs.audit(*data[:3], wrong, 0, len(rows))
    assert changed["traced_outcomes"]["failed flight"] == changed["traced"] == 1


def test_demoting_a_strict_lower_booking_to_quiet_cannot_remove_a_pair(pilot_rows):
    rows, (adjacent, back, ports, _) = pilot_rows
    keys = np.column_stack((np.arange(len(rows)), adjacent))
    slot = next(i for i, peer in enumerate(adjacent[8]) if peer == 17)
    remote = back[8, slot]
    wrong = rows.copy()
    # Give the lower owner a consistent quiet receipt but leave its partner's
    # record undisturbed. Then demote both while keeping their 0/2 preloads.
    wrong[8, 6 + slot] &= 0b11100011
    for both in (False, True):
        if both:
            wrong[17, 6 + remote] &= 0b11100011
            wrong[17, 6 + remote] |= 16
        with pytest.raises(ValueError, match="live guard"):
            shard_pairs.audit(keys, ports, ports[adjacent, back], wrong, 0, len(rows))
    # Change both inputs to one as well: the forged quiet records now agree
    # with each other, but contradict the material seen before this service.
    for owner, local_slot in ((8, slot), (17, remote)):
        wrong[owner, 6 + local_slot] = int(wrong[owner, 6 + local_slot]) & ~3 | 1
    with pytest.raises(ValueError, match="Discontinuous repeat-service load"):
        shard_pairs.audit(keys, ports, ports[adjacent, back], wrong, 0, len(rows))


def test_first_shard_must_match_the_release():
    with pytest.raises(ValueError, match="Wrong first shard"):
        shard_pairs.decode(HERE / "pilot.json", "level13")


def test_source_and_chart_identity_precede_readback_or_enrollment(pilot_rows):
    rows, (adjacent, back, ports, _) = pilot_rows
    with pytest.raises(ValueError, match="typed row"):
        audit_records("unused", rows[:, :16], adjacent, back)
    with pytest.raises(ValueError, match="typed row"):
        audit_records("unused", rows, adjacent[:, ::-1], back)
    fixture = json.loads((HERE / "pilot.json").read_text())
    del fixture["source_sha256"]["joined_run.cpp"]
    with pytest.raises(ValueError, match="source bindings"):
        generate(0, 0, fixture)
    keys = np.column_stack((np.arange(len(rows)), adjacent))
    keys[8, 1 + np.where(adjacent[8] == 17)[0][0]] = 8
    with pytest.raises(ValueError, match="physical gateway"):
        shard_pairs.audit(keys, ports, ports[adjacent, back], rows, 0, len(rows))


def test_repeated_roster_entry_is_rejected(bank):
    _, pairs = enroll(bank, 20)
    with pytest.raises(ValueError, match="two enrolled trials"):
        measurements(bank, pairs + pairs)
