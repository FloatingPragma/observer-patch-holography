"""Forecast two-mark arrivals with the two earlier positions of each arm.

The inputs stop at seven. The transfer table comes from the registered
one-mark visits. The second aperture and the orientations come from
shared comparisons alone.
"""

import json

import numpy as np

from . import collision_centres as cc
from . import collision_space as cs
from . import kinematic_inference as ki
from .registration import HERE, digest

FILE = HERE / "collision_forecast.json"
STOPS = (11, 15, 19, 23)


def predict(first_two, hands):
    # Wires for D and F are tapped with equal probability. Keep the
    # probability of no arrival. It is part of the prediction.
    ap = ki.aperture(ki.coefficients(), 0)
    params = ki.infer(cs.half_space(first_two), ap)
    later = ap[np.array(STOPS) - 3]
    coords = cs.ball(ki.forward(params, later))
    a, b, x, y = np.moveaxis(later, -1, 0)
    w, u, v = np.moveaxis(params.reshape(-1, 2, 3), -1, 0)
    m = (w @ a.T + (1 - w) @ b.T + u @ x.T - v @ y.T) / 4
    p = np.concatenate((m[..., None], m[..., None] * coords), axis=-1)
    return np.array([p @ change for change in hands])


def run():
    raw = json.loads(cs.FILE.read_bytes())
    names = raw["settings"]
    k = names.index("0.3")
    references = [names.index(t) for t in cc.PILOTS]
    a, b = [
        cc.cardinal(cs.tape(panel["joint"], raw["masks"]), raw["grid"], names)
        for panel in (raw["trials"][0], raw["filtered"])
    ]
    change = np.linalg.solve(a[0, references], b[0, references])
    second = b[:, k:] @ np.linalg.inv(change)
    # Two independent readers. Each uses only one detector's training
    # columns to locate each launch. Both predict both instruments.
    forecasts = []
    for view in (a[:, k:], second):
        left, right = [
            predict(cc.position(bank).reshape(9, 2, 3), [np.eye(4), change])
            for bank in view
        ]
        forecasts.append(
            {
                "alternating": np.einsum("bjmd,de,bkme->bmjk", left, cc.ETA, right)
                / 16,
                "two_marks": np.einsum("bjm,bkm->bmjk", left[..., 0], right[..., 0]),
                "left": left,
                "right": right,
            }
        )
    for data in forecasts:
        assert (data["alternating"] > 0).all()
        assert (data["two_marks"] >= data["alternating"]).all()
    return {
        "manifest_sha256": raw["manifest_sha256"],
        "training_sha256": digest(cs.FILE),
        "later_writes": STOPS,
        "from_first_team": {key: cs.clean(a) for key, a in forecasts[0].items()},
        "disagreement_before_testing": {
            key: float(abs(forecasts[0][key] - forecasts[1][key]).max())
            for key in forecasts[0]
        },
    }


if __name__ == "__main__":
    print(json.dumps(run(), separators=(",", ":")))
