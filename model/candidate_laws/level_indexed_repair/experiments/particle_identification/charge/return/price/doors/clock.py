"""Recover a fresh batch price from the serial meter clock without the opening."""

from collections import Counter
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def issues(stages, meter):
    """Read only the meter's compact words and external grant admissions."""
    grants = ticks = 0
    for stage in stages:
        assert stage["grants"] == [meter]
        grants += 1
        for word in bytes.fromhex(stage["books"].get(str(meter), "")):
            assert word < 6
            if word >= 3:
                ticks += 1
            else:
                yield word, grants, ticks


def direct_thresholds(batches, roster, meter):
    """Read only the three payees' receipts in the independent batch forks."""
    first = {}
    assert len(batches) == 5
    for dose, stage in enumerate(batches):
        assert stage["grants"] == [meter] * dose
        for side, u in enumerate(roster[str(meter)][0]):
            for word in bytes.fromhex(stage["books"].get(str(u), "")):
                assert 3 <= word < 6 and roster[str(u)][1][word - 3] == meter
                first.setdefault(side, dose)
    assert set(first) == {0, 1, 2}
    return first


def check():
    with gzip.open(HERE / "books.json.gz") as f:
        data = json.load(f)
    meter = data["meter"]
    assert meter == 32674353
    counts = Counter()
    for name, trial in data["cases"].items():
        roster = data["rosters"][int(name.split("/")[0])]
        assert set(trial["waits"]) == {"0", "1", "2"}
        for assay in trial["waits"].values():
            serial = list(issues(assay["serial"], meter))
            predicted = {}
            h, first, zero = serial[0]
            assert zero == 0 and first in (1, 2)
            for i, (side, grants, ticks) in enumerate(serial):
                assert side == (h + i) % 3
                assert grants + ticks == first + i
                predicted.setdefault(side, grants + ticks)
            observed = direct_thresholds(assay["batches"], roster, meter)
            assert predicted == observed
            counts["assays"] += 1
            counts["issues"] += len(serial)
            counts["first"] += len(predicted)
            # Controls. Ignore receipts, or include those after the issue.
            final_ticks = serial[-1][2]
            assert final_ticks == sum(
                word >= 3
                for stage in assay["serial"]
                for word in bytes.fromhex(stage["books"].get(str(meter), ""))
            )
            for side, grants, _ in serial[:3]:
                counts["grants_only"] += grants != observed[side]
                counts["last_credit"] += grants + final_ticks != observed[side]
    assert counts == dict(
        assays=90, issues=456, first=270, grants_only=84, last_credit=252
    )
    print(dict(counts))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run the clock comparison with assertions enabled")
    check()
