"""Check the work comparison using just the collection records, then replay."""

from collections import Counter
import gzip
import json
from math import exp

from . import available, checks


def receiver(window, observer):
    paid, waiting = [], 0
    for kind, _, _, decision, replies in window:
        assert kind == "reserve"
        assert [who for who, _, _ in replies].count(observer) == 1
        assert all(k == "readiness" for _, k, _ in replies)
        assert len(replies) == 2
        ready = all(v == "ready" for _, _, v in replies)
        if not ready:
            assert decision == "waiting"
            waiting += 1
            continue
        assert decision in ("transferred", "empty_reserve")
        paid.append(int(decision == "transferred"))
    return tuple(paid), waiting


def test_receiver_only():
    runs = json.loads(gzip.decompress(available.RECORD.read_bytes()))
    outcomes = Counter()
    waits = Counter()
    for entry in runs:
        i, j = entry["collection"]
        home = 6 if entry["seed"][1] == 38 else 19
        decisions, w = receiver(entry["reports"][i:j], home)
        outcomes[home, decisions] += 1
        waits[home] += w
    assert outcomes == {
        (6, (1,) * 8 + (0,)): 8,
        (6, (0,) * 9): 4,
        (19, (1, 1, 1, 0)): 8,
        (19, (1, 0, 0, 0)): 8,
    }
    assert waits == {6: 30, 19: 2}


def test_joint_approval_and_expenditure():
    # Fix the sum and vary every split achievable with the eight half units.
    empty = exp((available.GAMMA - 3) / 16)
    for h in range(9):
        a, b = (empty * exp(-n / 32) for n in (h, 8 - h))
        assert abs(a * b / empty**2 - exp(-4 / 16)) < 1e-14
    assert set(checks()) == {"recoverable_work", "outside_collection"}
