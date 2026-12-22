"""Apply the frozen level 1 calibration to new level 2 preparations."""

import argparse
from collections import Counter
from functools import partial
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from .. import work_packets
from ..read import delivery
from . import calibrate as frozen
from .rule import BOOKINGS, PRICES, TRANSFER, Reaction


def records(root, ledger, level, seed, label, hand):
    name = f"L{level}-{seed}-{hand}-{label}"
    receiver = partial(work_packets.receive, reactions=Reaction(PRICES[label]))
    info, tape, _ = delivery(
        root / "records" / name, ledger[name], level, seed, receive=receiver
    )
    return frozen.comparisons(info, tape)


def read(training, fresh):
    original = json.loads((training / "manifest.json").read_bytes())
    path = fresh / "manifest.json"
    ledger = json.loads(path.read_bytes())
    expected = {
        f"L{level}-{seed}-{hand}-{label}"
        for level, seed in TRANSFER
        for hand in ("loom", "spindle")
        for label in PRICES
    }
    if set(ledger) != expected:
        raise ValueError("Incomplete transfer survey")
    rows = {}
    for label in PRICES:
        groups = []
        for level, seed in BOOKINGS:
            if level == 1:
                r = records(training, original, level, seed, label, "spindle")
                groups.append(r[r[:, 0] != 1])
        train = np.vstack(groups)
        for level, seed in TRANSFER:
            a, b = [
                records(fresh, ledger, level, seed, label, hand)
                for hand in ("spindle", "loom")
            ]
            np.testing.assert_array_equal(a, b)
            rows[f"L{level}-{seed}-{label}"] = frozen.compare(train, a[a[:, 0] == 1])
    return {"manifest": sha256(path.read_bytes()).hexdigest(), "rows": rows}


def totals(rows, label):
    scores = {k: Counter() for k in ("opposite", "ordinary", "loss")}
    for tag, row in rows.items():
        if tag.endswith("-" + label):
            for key, counts in row["scores"].items():
                if sum(counts.values()) != row["testing"]:
                    raise ValueError("Missing forecast")
                scores[key].update(counts)
    return scores


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("training", type=Path)
    parser.add_argument("fresh", type=Path)
    args = parser.parse_args()
    report = read(args.training, args.fresh)
    (args.fresh / "report.json").write_bytes(
        (json.dumps(report, indent=2, allow_nan=False) + "\n").encode()
    )
    print(report["manifest"])
    for label in PRICES:
        print(label, totals(report["rows"], label))
