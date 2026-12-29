"""Freeze a payment prediction for every rotated launch and second-door detector."""

import hashlib
import json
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


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(digest(predictions(F["Response"]())))
