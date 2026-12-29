"""What can a fresh detector learn from the archived two-slot target?"""

import gzip
import json
from pathlib import Path


BOOKS = (
    Path(__file__).parent / "experiments" / "particle_identification"
    / "joint" / "inertial_work" / "books.json.gz"
)
TARGET = "32676884"
DONOR = {32676979: "A", 32676891: "B"}


def test_full_panels_tie_but_preparation_words_separate():
    """Compare every field available to the meter, then unblind the two receipts."""
    arms = json.loads(gzip.decompress(BOOKS.read_bytes()))
    assert len(arms) == 2
    orders = set()
    for arm in arms:
        incoming = arm["roster"][TARGET][1]
        orders.add(tuple(incoming))
        assert set(arm["targets"]) == {"-1", "0", "1"}
        for cases in arm["targets"].values():
            reference = cases["AA"]
            first, second = reference["cuts"]
            assert first != second and first != cases["00"]["cuts"][0]
            assert len(bytes.fromhex(reference["release"][TARGET])) == 6
            assert reference["cleared"] != second
            for key in ("AA", "BB", "AB", "BA", "TT"):
                case = cases[key]
                assert set(case) == {"words", "cuts", "release", "cleared"}
                for field in ("cuts", "release", "cleared"):
                    assert case[field] == reference[field]

                # Compact receipts 3, 4 and 5 address the local incoming list.
                for slot, block in zip(key, case["words"], strict=True):
                    if slot == "T":
                        assert block == {}
                        continue
                    words = bytes.fromhex(block[TARGET])
                    assert len(words) == 3 and all(3 <= w <= 5 for w in words)
                    assert {DONOR[incoming[w - 3]] for w in words} == {slot}
    assert len(orders) == 2
