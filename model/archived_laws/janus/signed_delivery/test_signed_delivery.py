"""End-to-end comparisons with fixed detector choices and temporal controls."""

from dataclasses import replace
from itertools import combinations
import json
from pathlib import Path

import pytest

from .. import law
from . import delivery, reader, trial


RECORDS = json.loads(Path(__file__).with_name("results.json").read_text())["runs"]


def test_bookings():
    assert [(r["level"], r["seed"], r["offset"]) for r in RECORDS] == [
        (level, seed, 1000000) for level in (0, 1)
        for seed in (321, 881, *range(43941000, 43941004))
    ] + [(1, 20261224, 1000000), (1, 20261224, 2000000), (1, 881, 2000000)]
    assert RECORDS[-1]["pages"] != RECORDS[7]["pages"]
    for row in (RECORDS[7], RECORDS[-1]):
        assert row["panels"] == [[28, 25], [37, 33], [42, 38]]
        assert row["oddFaces"] == 28
        assert row["contacts"] == [[22, 21], [33, 30], [32, 29]]
        assert row["retained"] == [40, 38]
    assert RECORDS[-2]["pages"] != RECORDS[-3]["pages"]
    assert RECORDS[-2]["retained"] == RECORDS[-3]["retained"] == [28, 25]
    assert all(r["counts"]["10"] > 0 and "10" not in r["straight"] for r in RECORDS)


@pytest.mark.parametrize("record", RECORDS)
def test_delivery(record):
    assert record == trial.run(record["level"], record["seed"], record["offset"])
    for k in ("counts", "straight", "comparisonCounts", "straightContacts"):
        assert sum(record[k].values()) == 15504
    assert "10" not in record["straightContacts"] and record["comparisonCounts"]["10"] > 0


def test_receiver_uses_content():
    page = law.Page(1, 1, 1, 1)
    first = delivery.Entry(0, 0, ((0, ((0, page),)),), ())
    copy = replace(first)
    assert reader.shared(first, copy) == {(0, 0): 1}
    with pytest.raises(ValueError, match="Conflicting"):
        reader.shared(first, replace(first, fresh=((0, ((0, law.Page(-1, 1, 1, -1)),)),)))
    peer = delivery.Entry(1, 0, ((1, ((1, page), (0, page))),), ())
    assert reader.read([peer]) == {(1, 0): 2}
    assert reader.read([peer], comparisons=True) == {(1, 0): 3}
    with pytest.raises(ValueError, match="repeated"):
        reader.read([replace(first, fresh=first.fresh*2)])
    for packet in ((), ((0, page), (0, page))):
        with pytest.raises(ValueError, match="Empty packet or repeated author"):
            reader.read([replace(first, fresh=((0, packet),))], comparisons=True)


def test_ties_and_repeated_pairs():
    # The third simultaneous source prevents an exclusive pair. A pair
    # appearing in two books still contributes just one edge.
    events = {0: 0b111, 1: 0b1100, 2: 0b1100, 3: 0b10001}
    assert reader.pairs(events, range(5)) == {12, 17}
    assert reader.census(events, range(5)) == {"2": 1}
    expected = [len(reader.pairs(events, group)) for group in combinations(range(6), 5)]
    assert reader.census(events, range(6)) == {str(x): expected.count(x) for x in set(expected)}
