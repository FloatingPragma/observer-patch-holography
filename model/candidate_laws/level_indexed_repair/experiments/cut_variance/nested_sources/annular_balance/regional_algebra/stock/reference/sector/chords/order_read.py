"""Check the radial-direction order against every fast marked transverse return."""

from fractions import Fraction as F
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def check():
    data = json.loads(gzip.decompress((HERE / "readings.json.gz").read_bytes()))
    measured = {}
    for depth in [3, 4, 5]:
        lengths = []
        for pair in ["0-1", "0-2", "1-2"]:
            readings = set()
            for records in data["sources"].values():
                for way in [0, 1]:
                    row = records[f"{depth}/{pair}/{way}/fast"]
                    assert row["turnaround"] == 0
                    payer = str(row["clockPayers"][0])
                    ticks = row["callerReceipts"][payer]
                    assert ticks == row["callerTicker"]
                    readings.add(ticks)
            assert len(readings) == 1
            lengths.append(readings.pop())
        measured[depth] = lengths
    assert measured == {3: [8, 12, 8], 4: [12, 10, 8], 5: [12, 10, 10]}
    small_ab, small_ac, _ = measured[3]
    large_ab, large_ac, _ = measured[4]
    assert small_ab < small_ac and large_ac < large_ab
    small = F(small_ac - small_ab, small_ac + small_ab)
    large = F(large_ab - large_ac, large_ab + large_ac)
    assert (small, large) == (F(1, 5), F(1, 11))
    print("Marked round trips AB, AC, BC:", measured)
    print("Strict reversal survives per-reading relative error below", min(small, large))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions to verify the readings.")
    check()
