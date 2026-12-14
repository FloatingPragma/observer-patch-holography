"""Portable checks for every member without the external catalogue or full journal."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
import json
import struct

import pytest

from . import collective_index as m

DATA = m.DATA.read_bytes()


def test_replay():
    assert sha256(DATA).hexdigest() == m.PIN
    summary = m.summary(DATA)
    assert summary == json.loads(m.OUT.read_bytes())
    assert summary["anchors"]["twice_radius_compactness"] == 136062
    assert summary["anchors"]["twice_radius_mass_length"] == 33997
    assert summary["all_homes"]["count"] == 885430
    assert summary["all_homes"]["twice_radius_compactness"] == 863486
    assert summary["measured_gravitational_masses"] == 0
    assert summary["open_only"]["some_only"] == 8


def test_all_members():
    magic, version, n, z = struct.unpack_from("<4sIII", DATA)
    assert (magic, version, n, z) == (b"RGC1", 1, 139530, 885430)
    table = struct.iter_unpack("<QHHBB", DATA[16 : 16 + 14 * n])
    pos = 16 + 14 * n
    stats = Counter()
    sizes = Counter()
    addresses = set()
    for key, _, _, repairs, flags in table:
        sizes[repairs] += 1
        stats["open"] += int(bool(flags & 3))
        rows = list(struct.iter_unpack("<IH", DATA[pos : pos + 12 * repairs]))
        pos += 12 * repairs
        home, d = min(rows)
        assert key // 3 == home and max(q[1] for q in rows) <= 65535
        addresses.update(h for h, _ in rows)
        wait = [13952 - date for _, date in rows if 0 < date < 13952]
        if len(wait) == len(rows):
            stats["complete"] += 1
            assert min(wait) < max(wait) <= 6 * min(wait)
            assert max(wait) - min(wait) <= len(rows) - 1
            stats["double"] += int(max(wait) >= 2 * min(wait))
            stats["tight"] += int(100 * max(wait) <= 101 * min(wait))
        elif wait:
            stats["partial"] += 1
            stats["anchor_missing"] += int(d >= 13952)
        else:
            stats["unknown"] += 1
    assert pos == len(DATA) and len(addresses) == z
    assert sizes == {3: 119168, 4: 17213, 5: 2638, 6: 420, 7: 79, 8: 12}
    assert stats == dict(
        open=23,
        complete=136036,
        partial=54,
        anchor_missing=28,
        unknown=3440,
        double=66,
        tight=129170,
    )


def test_lookups():
    x = m.read(DATA, group=5708243354)
    assert x == m.read(DATA, home=1902747829)
    assert x["excess_allowance_ratio"] == "6" and x["anchor_lapse_upper"] == "7/6"
    assert x["flags"] == 8 and not x["open"]
    assert sum(c["anchor"] for c in x["centres"]) == 1
    for row in x["centres"]:
        d = row["observer_zero_receipt"]
        u = Fraction(row["lapse_upper"])
        assert (u - 1) * (13952 - d) == 1
        h = Fraction(
            row["if_static_vacuum_and_receiver_at_least_twice_rim"]["compactness_upper"]
        )
        assert u * u * (1 - h) == 1 - h / 2
        assert row["measured_gravitational_mass"] is row["excitation_rest_mass"] is None
    x = m.read(DATA, group=11031218718)
    assert (
        not x["open"] and x["anchor_lapse_upper"] is x["excess_allowance_ratio"] is None
    )
    assert sum(r["lapse_upper"] is not None for r in x["centres"]) == 4
    assert m.read(DATA, group=5975285497)["open"]
    assert len(m.read(DATA, group=6279214276)["centres"]) == 16
    for kwargs in (
        {},
        {"group": 1},
        {"home": 0},
        {"group": 4076873503, "home": 1358957834},
    ):
        with pytest.raises(ValueError):
            m.read(DATA, **kwargs)
    with pytest.raises(ValueError):
        m.unpack(DATA[:-1])
