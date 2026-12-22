"""Check what can be read from the common-receiver counts alone."""

import gzip
from itertools import product
import json
from pathlib import Path

RECEIPT = Path(__file__).with_name("records.json.gz")


def test_original_counts_distinguish_departure_from_conversion():
    document = json.loads(gzip.decompress(RECEIPT.read_bytes()))
    starts = document["starts_per_arm"]
    assert set(map(tuple, document["sign_words"])) == set(product((1, -1), repeat=4))
    for source in document["sources"].values():
        for load, stations in source["cohorts"].items():
            input_number = sum(map(int, load))
            for station in stations:
                rows = station["native"]
                assert sum(count for _, count in rows) == starts
                assert len({index for index, _ in rows}) == len(rows)
                cleared = []
                for index, count in rows:
                    assert 0 <= index < 16 * 32 * 3 and count > 0
                    mask, level = divmod(index % (32 * 3), 3)
                    assert mask.bit_count() == input_number
                    if mask % 8 == 0 and level > 0:
                        cleared.append(count)
                if input_number:
                    assert sum(cleared) > 0
                # A receiver can be excited with both source sites clear and
                # the material still in its outlets. A supplied control transfers
                # the two input codes into its neutral memory.
                levels = []
                for board in station["supplied_control_a_b"]:
                    events = [
                        (rung, marks, stored, board[rung][marks][stored])
                        for rung, marks, stored in product(range(4), range(3), range(2))
                        if board[rung][marks][stored] > 0
                    ]
                    assert len(events) == 1
                    rung, marks, stored, count = events[0]
                    assert (
                        marks == 0 and stored == bool(input_number) and count == starts
                    )
                    levels.append(rung)
                assert levels == [input_number, input_number + (input_number == 2)]


def test_receiver_clock_covers_distinct_pair_only_outputs():
    document = json.loads(gzip.decompress(RECEIPT.read_bytes()))
    for instrument in document["independent_receiver_calibrations"]:
        near, far = instrument["adjacent"]["interval"]
        for key, n in (("held_two_step", 2), ("held_three_step", 3)):
            low, high = instrument[key]["interval"]
            assert n * near <= high and low <= n * far
        assert (
            instrument["held_three_step"]["interval"][0]
            > instrument["held_two_step"]["interval"][1]
        )
