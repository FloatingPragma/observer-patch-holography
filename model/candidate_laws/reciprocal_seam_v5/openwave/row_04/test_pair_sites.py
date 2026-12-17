"""Independent local selector, alias control and readout limits for the 352 pairs."""

from collections import Counter

import pytest

from . import pair_sites as s


def test_registered_detector_and_all_available_exits():
    pairs = s.cases()
    assert Counter(abs(x - y) for x, y in (r["charges"] for r in pairs)) == {
        1: 146,
        3: 60,
        4: 146,
    }
    assert sum(r["bothIsolated"] for r in pairs) == 156
    assert sum(r["centres"] == 2 for r in pairs) == 13
    walls = []
    for case in pairs:
        assert case["flux"] == 0 and case["loads"] == [1, 1]
        assert case["fields"][0] == [0, 0, 0]
        prompts = []
        for i, loads in enumerate(case["terminalLoads"]):
            assert loads.count(1) == 1 and set(loads) <= {1, 2, None}
            k = loads.index(1)
            assert case["adjacent"][i][k] == case["homes"][1 - i]
            assert case["fields"][i][k] == 0
            prompts.append(case["priority"][i][k])
            walls.extend(case["adjacent"][i][j] for j, n in enumerate(loads) if n == 2)
        assert prompts[0] == prompts[1] > 0
    assert len(walls) == 1021 and len(set(walls)) == 1019


def test_opening_aliases_even_with_both_charges_and_incident_currents():
    data = s.read()
    pairs, world = s.verify(data)
    openings = {v[0]: v[1:] for v in world["rows"]}
    raw = {row[0]: bytes.fromhex(row[3]) for row in data["rows"]}
    charges = {row[0]: row[4][4] for row in data["rows"]}
    buckets = Counter()
    hard = []
    for i, case in enumerate(pairs):
        x, y = case["homes"]
        for z in case["adjacent"][0]:
            if y == z or not all(v[y] == v[z] for v in world["views"]):
                continue
            assert raw[y][1] == 1 and raw[z][1] == 2
            buckets["space"] += 1
            if openings[y] != openings[z]:
                continue
            buckets["opening"] += 1
            if charges[y] != charges[z]:
                continue
            buckets["charge"] += 1
            j, k = (case["adjacent"][0].index(a) for a in (y, z))
            if raw[x][4 + j] & 15 == raw[x][4 + k] & 15:
                hard.append((i, x, y, z))
    assert buckets == {"space": 115, "opening": 69, "charge": 28}
    assert len(hard) == 19
    assert hard[0] == (15, 1511052293, 1511052301, 1511052295)


def test_missing_wall_and_wrong_partner_fail():
    for misidentify in (False, True):
        data = s.read()
        if misidentify:
            data["homes"][15][1] = 1511052295
        else:
            # A lower in place of the double carries the same charge.
            row = next(t for t in data["rows"] if t[0] == 1511052295)
            b = bytearray.fromhex(row[3])
            assert b[1] == 2 and row[4][4] == -3
            b[1] = 1
            row[3] = b.hex()
        with pytest.raises((ValueError, AssertionError)):
            s.verify(data)
