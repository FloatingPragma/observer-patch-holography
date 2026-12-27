"""Passive angular rates versus an active signal on the same settlements."""

import json

from . import echo


def test_echo():
    result = echo.collect()
    assert result == json.loads(echo.RECORD.read_text(encoding="utf-8"))
    assert result["count"] == 2 + 4*16 + 96
    assert result["pilot"] == {"43": "000111011101", "45": "000111011101"}
    assert result["direct"] == [0]
    assert [int(j) for j, misses in result["excluded"].items() if not misses] == [0]
    rows = result["settings"]
    assert len(rows) == 16
    for row in rows:
        t = row["arrival"]
        wait = row["wait"]
        assert row["direct_arrival"] == t == (None if wait is None else 5+wait)
        if wait == 0:
            prefix = ("12113", "30331")[row["arm"]] if row["home"] == 43 else "12111"
            assert row["counts"].startswith(prefix)
            assert row["elapsed"] == (7 if row["home"] == 43 else 5)

    # Each row of the calibration system counts the occurrences of m=0,...,3
    # minus the passive histogram over exactly the same pre-readout interval.
    pivots = {}
    for row in rows:
        if row["arrival"] is None:
            continue
        seq = row["counts"]
        active = seq[1:row["arrival"]-1]
        assert sum(map(int, active)) == row["before"]
        delta = [active.count(str(j)) - len(active)*(str(j) == seq[0]) for j in range(4)]
        assert sum(delta) == 0
        for j in range(4):
            v = delta[j]
            if v:
                if j not in pivots:
                    pivots[j] = delta
                    break
                old = pivots[j]
                delta = [a*old[j] - v*b for a, b in zip(delta, old, strict=True)]
    assert len(pivots) == 3
