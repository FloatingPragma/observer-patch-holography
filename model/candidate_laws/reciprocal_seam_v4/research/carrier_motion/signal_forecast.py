"""Predict unseen simultaneous first arrivals before the late timing trials.

Each receiver gets only its own first counts at two early stops together
with the three reference axes of the one-mark transfer calibration.
"""

import json

import numpy as np

from . import collision_forecast as law
from . import signal_reader as sr
from .registration import HERE, digest

FILE = HERE / "signal_forecast.json"
PILOTS = ("E5", "F5", "F3")


def forecast(cal, early, tags):
    local = sr.recover(cal, early)
    refs = [tags.index(p) for p in PILOTS]
    start = tags.index("0.3")
    gram = local["overlap"]
    core = gram[np.ix_(refs, refs)]
    basis = np.linalg.cholesky((core + core.T) / 2)
    # The two taps play different roles. Use opposite triangle entries
    # for the launches on the two separately released paths.
    result = []
    for g in (gram, gram.T):
        xy = np.linalg.solve(basis, g[start:, refs].T).T[:, [0, 2, 1]]
        later = law.predict(xy.reshape(9, 2, 3), [np.eye(4)])[0]
        result.append(later.transpose(1, 0, 2))
    return np.stack(result)


def run():
    meta, cal, (early,) = sr.load()
    # Direct detector. The changed detector is an independent check.
    predictions = []
    for end in (0, 1):
        own = sr.local(cal, end)
        train = sr.local(early[0], end)
        x = forecast(own, train, meta["panels"][0])
        predictions.append(x)
    return {
        "manifest_sha256": meta["manifest_sha256"],
        "training_sha256": digest(sr.SOURCE),
        "stops": list(law.STOPS),
        "calibration": PILOTS,
        "slots": [x + 1 for x in sr.SLOTS],
        "ordering": [
            "receiver",
            "arm",
            "late stop",
            "launch",
            "four predicted coefficients",
        ],
        "forecasts": np.array(predictions).round(12).tolist(),
    }


if __name__ == "__main__":
    print(json.dumps(run(), separators=(",", ":")))
