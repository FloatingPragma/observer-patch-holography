"""Freeze a payment prediction for every rotated launch and second-door detector."""

import hashlib
import json
from collections import Counter
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
F = runpy.run_path(str(HERE / "feedback.py"))
R = F["R"]
OLD = F["OLD"]
MENU = R["MENU"]


def predictions(table):
    # The first enrollment supplies the matched exterior blank.
    data = OLD["load"](HERE / "books.json.gz")
    frames = F["read_frames"](data, table)
    result = []
    for index, (inward, _, probes) in enumerate(data["rows"][::2]):
        assert not inward
        q = table.blank[tuple(frames[f][0] for pair in probes[""] for f in pair)]
        rotation = 1 + index % 5
        row = {}
        for arm in MENU:
            grants = F["deposits"](
                (i + rotation) % 6 for c in arm for i in F["T"]["BATCH"][c]
            )
            row[arm] = table.predict(q, 2, grants)
        result.append((rotation, row))
    return result


def digest(rows):
    return hashlib.sha256(json.dumps(rows, separators=(",", ":"), sort_keys=True).encode()).hexdigest()


def check(table):
    rows = predictions(table)
    target = "64311e57ec11b57196e7f2d2485a76d55ab5118c3f3fb00522f327396e65d83a"
    assert digest(rows) == target
    data = OLD["load"](HERE / "second.json.gz")
    frames = F["read_frames"](data, table)
    observed = []
    meter = runpy.run_path(str(HERE / "resolve.py"))["Meter"](table)
    totals = Counter()
    for (rotation, row), (turn, runs, trials) in zip(rows, data["rows"], strict=True):
        assert rotation == turn and set(trials) == set(MENU)
        assert set(runs) == set(MENU[1:])
        actual = {}
        paid = {"": (F["EMPTY"], F["EMPTY"])}
        for arm in MENU:
            if arm:
                paid[arm] = tuple(
                    F["combine"](a, b)
                    for a, b in zip(paid[arm[:-1]], frames[runs[arm]], strict=True)
                )
            exits, returns = paid[arm]
            assert F["refunds"](exits, 2) == returns
            assert len(trials[arm]) == 6 and all(len(p) == 2 for p in trials[arm])
            word = tuple(frames[f][0] for pair in trials[arm] for f in pair)
            actual[arm] = exits, word
            assert actual[arm] == row[arm], (rotation, arm, actual[arm], row[arm])
            q = meter.read(exits, 2, word)
            if not arm:
                origin = q
            shift = F["add"](q, F["T"]["scale"](-1, F["add"](origin, table.displacement(returns))))
            sites = ((i + rotation) % 6 for c in arm for i in F["T"]["BATCH"][c])
            assert shift == table.displacement(F["deposits"](sites)) and shift[0] % 5 == 0
            totals["measurements"] += 1
            totals["launch feedback"] += int(any(returns))
            for p in (0, 1):
                choices = {
                    F["panel"](w, 1 - p) for _, w in row.values()
                    if F["panel"](w, p) == F["panel"](word, p)
                }
                assert F["panel"](word, 1 - p) in choices
                totals["ties", p] += int(len(choices) > 1)
        observed.append((turn, actual))
    assert digest(observed) == target
    return totals


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    table = F["Response"]()
    print(digest(predictions(table)))
    if (HERE / "second.json.gz").exists():
        print(check(table))
