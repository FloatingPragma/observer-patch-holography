"""Compare the frozen forecasts with all the later terminal trials."""

import json

import numpy as np

from . import collision_centres as cc
from . import collision_space as cs
from .registration import HERE, digest

LATER = HERE / "collision_later.json"
FORECAST = HERE / "collision_forecast.json"


def run():
    plan = json.loads(FORECAST.read_bytes())
    data = json.loads(LATER.read_bytes())
    assert plan["training_sha256"] == digest(cs.FILE)
    assert plan["manifest_sha256"] == data["manifest_sha256"]
    assert data["forecast_sha256"] == digest(FORECAST)
    assert data["stops"] == plan["later_writes"]
    n = len(data["pilots"])
    predictions = plan["from_first_team"]
    out = []
    for index, bank in enumerate(data["trials"]):
        records = [cs.tape(t, data["masks"]) for t in bank["joint"]]
        observed = np.array(
            [cc.cardinal(t, data["grid"], data["pilots"])[:, n:] for t in records]
        )
        observed = observed.transpose(1, 2, 0, 3)
        pred = np.stack(
            [np.array(predictions[label][index]) for label in ("left", "right")]
        )
        p = np.array(predictions["alternating"][index])
        q = np.array(predictions["two_marks"][index])
        dark, both = np.moveaxis(np.array(records)[:, :, n:, n:], 1, 0) / data["grid"]
        actual = dark / both
        # A volume check on the position-only control. Cases 0..3 have
        # identical initial positions but different launch contrasts.
        spread = np.ptp(actual[:, :4], axis=1)
        k, j = np.unravel_index(spread.argmax(), spread.shape)
        d = cc.position(observed) - cc.position(pred)
        out.append(
            {
                "receiver": bank["receiver"],
                "ordered_pairs": int(p.size),
                "minimum_two_marks": float(both.min()),
                "max_two_mark_error": float(abs(both - q).max()),
                "max_alternating_error": float(abs(dark - p).max()),
                "max_conditional_error": float(abs(actual - p / q).max()),
                "max_position_error": float(abs(d).max()),
                "max_velocity_error": float(
                    abs(np.diff(d, axis=2)).max() / (4 * cs.clock())
                ),
                "position_without_velocity": {
                    "write": data["stops"][k],
                    "right_preparation": int(j),
                    "same_left_start": cs.clean(actual[k, :4, j]),
                    "minimum_worst_error": float(spread[k, j] / 2),
                },
            }
        )
    return {
        "manifest_sha256": data["manifest_sha256"],
        "forecast_sha256": digest(FORECAST),
        "later_sha256": digest(LATER),
        "results": out,
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
