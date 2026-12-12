"""Independent checks on the four possible source words and a third spectator."""

from fractions import Fraction as F
import json
from pathlib import Path

DATA = json.loads(Path(__file__).with_name("readings.json").read_bytes())


def test_access():
    rows = DATA["words"]
    assert DATA["branch_checks"] == 32 and len(rows) == 8
    assert rows["110"]["shot"] == 0 and rows["000"]["shot"] == 50
    decoded = {}
    for key, row in rows.items():
        x, y = row["X"], row["Y27"]
        # At x=3 the sign partition separates 01 from 10 even without w.
        u = int(x == 6 or (x == 3 and y >= 0))
        v = x // 3 - u
        w = u - v - y
        decoded[x, y] = f"{u}{v}{w}"
        assert key == decoded[x, y]
    assert len(decoded) == 8
    assert rows["110"]["Y27"] == rows["000"]["Y27"] == 0
    assert rows["010"]["Y27"] == -1 and rows["100"]["Y27"] == 1


def test_forecast_and_cost():
    for p in map(F, ("0", "1/2", "7/13", "1")):
        cost = compact = signal = corrected = F(0)
        for key, r in DATA["words"].items():
            u, v, w = map(int, key)
            weight = (p if u == v else 1 - p) / 4
            cost += weight * F(r["total"])
            compact += weight * F(r["energy"])
            signal += weight * r["Y27"] ** 2
            corrected += weight * (r["Y27"] + w) ** 2
        assert cost == F(1, 4)
        assert (
            compact == (1 + p) / 48 == (F(5, 2) - signal) / 48 == (2 - corrected) / 48
        )
    assert DATA["agreement"]["compact"] == "1/24"
    assert DATA["disagreement"]["compact"] == "1/48"


def test_entropy():
    slopes = {k: tuple(map(F, stage["slope"])) for k, stage in DATA["panels"].items()}
    assert slopes["u"] == slopes["v"] == slopes["joint"] == (0, 0)
    assert slopes["compact"] == (1, 0) and slopes["corrected"] == (-1, 0)
    assert slopes["raw"] == (0, F(-1, 2))
    for name, panel in DATA["panels"].items():
        expected = (1, F(-1, 2)) if name == "raw" else (0, 0)
        assert tuple(map(F, panel["agreement_info_slope"])) == expected
