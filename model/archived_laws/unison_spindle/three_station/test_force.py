"""Recount at the holder only and compare every pair of matched histories."""

import json
import sys
from pathlib import Path
from itertools import product

import numpy as np

from . import force, spread, routes
from ...unison_weave.continuity import endpoints

HERE = spread.HERE
REPORT = json.loads((HERE / "force.json").read_bytes())


def test_spread():
    data = json.loads((HERE / "spread.json").read_bytes())
    assert json.loads(json.dumps(spread.run())) == data
    assert len(data) == 52
    assert sum(t["different"] for t in data) == 29
    assert sum(t["through_stop"] for t in data) == 22
    for row in data:
        if row["different"]:
            assert row["max_word"] <= row["max_holder"] + 1
    # Same answer for both inputs. Marginal discrepancy is half the
    # absolute difference of totals, irrespective of the entering background.
    for a, b, x, y in product(range(3), repeat=4):
        out = [abs((a + b + i) // 2 - (x + y + i) // 2) for i in [0, 1]]
        assert sum(out) == abs(a + b - x - y) <= abs(a - x) + abs(b - y)


def recount(info, tape, rows):
    slots, _ = endpoints(info)
    codes = routes.rec.sphere._codes(info).reshape(len(slots), -1, 3)
    u, v, x = [codes[:, 1:] // d % 3 for d in [27, 9, 3]]
    h, k, s = np.nonzero((u != 1) & (v == 1))
    charge = u[h, k, s].astype(int) - 1
    partner = np.asarray(info["partners"])[h, s]
    electric = tape["close"][k, slots[h, s]] * np.where(h < partner, 1, -1)
    aligned = (charge * electric > 0) == (x[h, k, s] == 1)
    for label in ["both", "positive", "negative"]:
        for j in (0, 1):
            use = abs(electric) > j * np.sqrt(3)
            if label != "both":
                use &= charge == (1 if label == "positive" else -1)
            ref = rows[label + "_" + str(j)]
            assert (use.sum(), aligned[use].sum()) == (ref["n"], ref["success"])


def test_force():
    for panel, ref in REPORT["pool"].items():
        for k in ("success", "n"):
            assert sum(REPORT[h][panel][k] for h in routes.larger.KEYS) == ref[k]
    for row in REPORT.values():
        assert (
            0.45
            < row["both_0"]["interval"][0]
            < 0.5
            < row["both_0"]["interval"][1]
            < 0.55
        )
    info, tape, _, _ = routes.rec.booking.receive(HERE.parent / "records/L2-6093")
    recount(
        info,
        tape,
        {k: force.summary(*v) for k, v in force.decisions(info, tape).items()},
    )


if __name__ == "__main__":
    for k in routes.larger.KEYS:
        info, tape, _, _ = routes.larger.read(Path(sys.argv[1]), "spindle", k)
        recount(info, tape, REPORT[k])
        print(k, "OK", flush=True)
