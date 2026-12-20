"""Read the thresholds and propagate a conservative timing bound."""

import json
from math import sqrt
import numpy as np
from ...unison_reply import packet
from .. import clock
from . import collect, predict

REPORT = predict.HERE / "read.json"
ERROR = 1e-9


def result():
    forecast = json.loads(predict.FILE.read_bytes())
    current = predict.predictions()
    for key in current:
        if key in ("angles", "thresholds"):
            np.testing.assert_allclose(forecast[key], current[key], atol=1e-12, rtol=0)
        elif current[key] != forecast[key]:
            raise ValueError("changed calibration or bound")
    intervals = collect.read()
    hits = [
        lo - ERROR <= p <= hi + ERROR
        for (lo, hi), p in zip(intervals, forecast["thresholds"], strict=True)
    ]
    resolved = [low > intervals[0][1] + 2 * ERROR for low, _ in intervals[1:]]
    summary = dict(
        receipt=packet.digest(collect.BOOK),
        intervals=intervals,
        hits=hits,
        controls_resolved=resolved,
    )
    if all(hits) and all(resolved):
        slack = intervals[0][1] + 2**-clock.STEPS + ERROR - forecast["thresholds"][0]
        bound = slack / forecast["bound"]["slope"]
        summary.update(max_fraction=bound, static_chord_limit=sqrt(bound * (2 - bound)))
    return summary


if __name__ == "__main__":
    data = result()
    if REPORT.exists() and json.loads(REPORT.read_bytes()) != data:
        raise ValueError("score changed")
    if not REPORT.exists():
        REPORT.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    print(data)
