"""Post-score execution checks. No detector draw enters gap.py."""

import json
from pathlib import Path

import numpy as np

from ...unison_reply import front, packet
from .. import trace
from ..belt import interval_runs, mail_runs, runs
from . import gap

SAVED = Path(__file__).with_name("gap.json")


def check(panel, source):
    if panel["receipt"] != packet.digest(source.BOOK):
        raise ValueError("archive mismatch")
    rows = iter(panel["rows"])
    error = 0.0
    misses = {1: np.zeros(3, dtype=int), 11: np.zeros(3, dtype=int)}
    for key, arm in source.load():
        info, _, h = arm
        # Generic five-component propagation reconstructs each read. The
        # active mask and its ordering map the input draws to the outputs.
        p = trace.probabilities(arm)
        active = gap.active(front._words(info))
        np.testing.assert_array_equal(active, h != 0)
        draw = runs.stream(int(key), 0).random(active.sum())
        np.testing.assert_array_equal(draw < p[active], h[active] > 0)
        position = active.ravel().cumsum().reshape(active.shape) - 1
        for home in (1, 11):
            row = next(rows)
            if (row["home"], row["run"]) != (home, key):
                raise ValueError("wrong target")
            k = row["read"] - 1
            if not active[k, home] or row["sign"] != h[k, home]:
                raise ValueError("bad reading")
            error = max(error, abs(p[k, home] - row["plus"]["nominal"]))
            j = position[k, home]
            misses[home] += (draw[j - 1 : j + 2] < p[k, home]) != (row["sign"] > 0)
    if next(rows, None) is not None or error >= 1e-10:
        raise ValueError("failed projection")
    return dict(
        max_error=float(error), offset_misses={h: v.tolist() for h, v in misses.items()}
    )


if __name__ == "__main__":
    data = json.loads(SAVED.read_bytes())
    for name, source in (("interval", interval_runs), ("mail", mail_runs)):
        print(name, check(data[name], source), flush=True)
