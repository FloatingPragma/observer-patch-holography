"""Check the path census against opposite contact order and withheld sign values."""

import pytest

from ..unison_relay.elapsed import circle_runs
from . import survival


def opposite(lab):
    """Remove the last mutually ready contact, largest home first, then reverse."""
    remaining = [3] * 20
    backwards = []
    while any(remaining):
        for a in reversed(range(20)):
            if not remaining[a]:
                continue
            b = int(lab[a, remaining[a] - 1])
            if remaining[b] and lab[b, remaining[b] - 1] == a:
                backwards.append((min(a, b), max(a, b)))
                remaining[a] -= 1
                remaining[b] -= 1
                break
        else:
            raise ValueError("cyclic contacts")
    return reversed(backwards)


def test_census():
    result = survival.report()
    assert result["counts"] == dict(
        starts=384,
        writes=1430,
        no_writes=43,
        strict=707,
        with_encounter=212,
        isolated_starts=7,
        encounters=610,
        vacancies=354,
        doubles=256,
        neither_read=220,
        one_read=237,
        both_read=153,
        same_write_at_least_one=57,
        both_later=96,
        distinct_homes_later=94,
        same_later_write=14,
        isolated=9,
    )
    (only,) = [r for r in result["isolated"] if r["single_encounter"]]
    assert only == dict(
        key="202612593",
        load=0,
        origins=[6, 15],
        meeting=1,
        sites=[6, 15],
        read=2,
        detectors=[12, 3],
        hops=3,
        single_encounter=True,
    )


def test_orders_and_signs():
    for panel in survival.PANELS:
        for key, arm in panel.load():
            info, tape, hand = arm
            # Keep only the appointments and the presence of a read.
            masked = info, {"lab": tape["lab"]}, hand != 0
            assert survival.trace(arm) == survival.trace(masked, opposite), key


def test_early_and_missing_read():
    arm = next(arm for key, arm in circle_runs.load() if key == "202612593")
    info, tape, hand = arm
    meetings, reads = survival.trace(arm)
    assert meetings == [(1, 0, (6, 15), (6, 15))]
    assert (reads[6], reads[15]) == ((2, 12), (2, 3))
    for k, site in [(0, 11), (1, 12)]:
        wrong = hand.copy()
        wrong[k, site] = 0 if k else 1
        with pytest.raises(ValueError, match="read mask"):
            survival.trace((info, tape, wrong))
