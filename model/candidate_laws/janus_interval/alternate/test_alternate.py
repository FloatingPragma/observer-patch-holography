"""An opening copy cannot reveal the intervention in these releases."""

import json

from .. import transit
from . import trial


def test_late_signal():
    saved = json.loads(trial.RECORD.read_text(encoding="utf-8"))
    near = trial.neighbours(1)
    for skip, arm in enumerate(("plain", "alternate")):
        actual = trial.collect(bool(skip))
        assert actual == saved[arm]
        for k, (sender, receivers, _) in enumerate(trial.CASES):
            arrivals = actual["readings"][str(trial.SEED + k)]
            for h in receivers:
                # One extra position for the intervention after the opening.
                first = len(transit.route(near, sender, h))
                assert first == (8 if k == 0 else 6)
                assert arrivals[str(h)] == [first, first + skip*(3 if k == 0 else 1)]
