"""Exercise the isolated ticket audit and the bounds of the transfer claim."""

import json
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).parent
TRAINS = HERE / (
    "experiments/source_cone_geometry/pulse_diamond/area_test/volume_matching/"
    "paid_cut/echo_survey/triangle/single_reply/four_observers/trains"
)


def test_return_order():
    # The existing four-observer scripts import a local module named read.
    subprocess.run([sys.executable, "-IBS", str(TRAINS / "check.py")], check=True)
    data = json.loads((TRAINS / "readings.json").read_text(encoding="utf-8"))
    clock = data["clocks"]
    assert sum(clock["complete"].values()) == 188
    assert clock["entry"]["gaps"]["312"] == [[4193, 4198]]
    assert clock["credit"]["gaps"]["444"] == [[2097, 2101], [2102, 2103], [2105, 2107]]
    changes = data["routes"]["changes"]
    assert len(changes) == 8
    assert {(b - a, y - x) for _, _, _, a, b, x, y in changes} == {(12, 5)}
    parity = data["routes"]["parity"]
    scores = [(r["564"] == 1 - m % 2, r["724"] == m % 2)
              for m, r in enumerate(parity) if m not in (10, 11)]
    assert [sum(a) for a in zip(*scores)] == [8, 10]
    assert sum(map(all, scores)) == 8


def test_transfer_limits():
    data = json.loads((TRAINS / "readings.json").read_text(encoding="utf-8"))["detector"]
    assert len(data["decoder"]) == 31
    assert data["supports"] == [[7], [8], [9, 10], [11, 12], [13]]
    rows = data["openings"]
    for seed, correct in (("1499", 8), ("1500", 6), ("1501", 16)):
        row = rows[seed]
        assert row["correct"] == row["changed"] == 16
        assert sum(v == m % 2 for m, v in enumerate(row["firstDecoder"])) == correct
    assert rows["1500"]["late"] == [[m, 1] for m in (0, 2, 8, 10)]
    held = rows["1502"]
    assert (held["correct"], held["unknown"], held["late"]) == (2, 12, [])
    assert held["waitTies"] == [[m, m + 1] for m in range(0, 16, 2) if m != 4]
    assert held["waitTies"] == held["allMarkTies"]
