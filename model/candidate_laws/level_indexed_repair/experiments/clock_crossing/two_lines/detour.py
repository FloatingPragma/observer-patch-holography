"""Cross-check a reported delay at the two ends of the flight."""

from collections import Counter
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
from statistics import median


HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "pulse.py"))


DIGESTS = {
    "whole": "dcfcec5696aa80f5c2e490f4352ae39da5e91291eb142f3d13f53bc8874d9e4a",
    "patch": "b7e79d4d9a6454128c1cfc288098e737f4fad6ac0cad59713bdad5f5e5a38e41",
}


def load(key):
    raw = gzip.decompress((HERE / ("detour-"+key+".json.gz")).read_bytes())
    assert sha256(raw).hexdigest() == DIGESTS[key]
    return json.loads(raw)


def readings(row):
    """The detector uses only its booked intakes and the two latest-credit reports."""
    [centre, known, delivered], = row["marks"]
    assert row["line"][7] == centre
    tip = row["path"][0]
    groups = P["intakes"](row["books"][str(tip)])
    payers = [side for g in groups for side in g]
    reports = []
    for j in range(5, 11):
        credit = next(i for i, seen in enumerate(delivered, 1) if seen >= 3*j)
        reply = next(i for i, seen in enumerate(known, 1) if seen >= credit)
        end = 0
        for k, g in enumerate(groups, 1):
            end += len(g)
            if end >= credit:
                break
        assert credit <= end and k < len(groups)
        clocks = tuple(payers[:end].count(u) for u in range(3))
        reports.append((j, credit, payers[credit-1], clocks, (reply+2)//3, delivered[credit-1]))
    return reports


def check(key):
    base = P["R"]["load"](key)
    data = load(key)
    outcomes = Counter()
    for row in data:
        tip, inlet = row["path"][:2]
        order = base["books"][str(tip)][1]
        arm = order.index(inlet)
        gap = row["gap"]
        shift = (gap+1)//2
        readings_here = readings(row)
        groups = P["intakes"](row["books"][str(tip)])
        assert len(groups) > 15
        for k, group in enumerate(groups[:15], 1):
            assert group == [i for i in range(3) if i != arm or k != shift]
        for j, credit, carrier, clocks, ack, mark in readings_here:
            lost = shift == j+4 and arm == 0
            delay = int(lost and key == "patch")
            guess = j+4+delay
            recovered = median(clocks)
            outcomes["dates"] += 1
            outcomes["measured"] += recovered == guess
            outcomes["ack"] += ack == j+7+delay
            outcomes["clock_and_echo"] += recovered+3 == ack
            outcomes["carrier"] += carrier == (2 if lost and not delay else 0)
            outcomes["returned_late"] += ack > j+7
            outcomes["tip_late"] += recovered > j+4
            outcomes["group_matches"] += (credit+2)//3 == guess
            outcomes["skipped"] += mark > 3*j
            assert mark == 3*(j+delay)
            assert all(clocks[i] == recovered for i in range(3) if i != arm)
    return outcomes


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    for key in ("whole", "patch"):
        print(check(key))
