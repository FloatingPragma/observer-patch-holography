"""Audit winding with the order of home reports on each complete track."""

from argparse import ArgumentParser
from pathlib import Path
from collections import Counter
import json
from .meters import require
from .scale import analyze


def bends(homes):
    # No time marks, turn signals, terminal counters or offers.
    cuts = (
        [0]
        + [k for k in range(1, len(homes) - 1) if homes[k - 1] == homes[k + 1]]
        + [len(homes) - 1]
    )
    require(
        len(cuts) == 7 and all(x != y for x, y in zip(homes, homes[1:])), "six legs"
    )
    legs = [b - a for a, b in zip(cuts, cuts[1:])]
    return list(zip(legs[::2], legs[1::2]))


def check(track):
    legs = bends(track["travel"])
    readings = track["durations"]
    audit = []
    for (a, b), (t, d, u) in zip(legs, readings, strict=True):
        require((a + b, a) == (t, u) and d <= abs(a - b), "blink timing")
        audit.append((a + b, abs(a - b), a))
    require(len({a * b for a, b in legs}) == 1, "inventory drift")
    require(sorted(legs[-1]) == sorted(track["terminal"]), "release")
    require(
        track["clock"] == all(x[1] == y[1] for x, y in zip(audit, readings)),
        "range flag",
    )
    corrected = dict(track, durations=audit)
    score, issues = analyze(corrected)
    require(not issues, "unexplained forecast")
    return score, legs


def report(root):
    data = json.loads((root / "report.json").read_text())
    out = {}
    for name, row in data.items():
        scores = out.setdefault(name.split("-")[0], Counter())
        anomalous = {tuple(k) for k, _ in row.get("exceptions", [])}
        for track in row.get("examples", []):
            result, pairs = check(track)
            scores.update(result)
            if tuple(track["start"]) in anomalous:
                print(
                    name,
                    track["start"],
                    [x[1] for x in track["durations"]],
                    [abs(a - b) for a, b in pairs],
                )
    for key, count in out.items():
        print(key, dict(count))


if __name__ == "__main__":
    cmd = ArgumentParser()
    cmd.add_argument("root", type=Path)
    print("Unison Tally with impacts. The final law remains open.")
    report(cmd.parse_args().root)
