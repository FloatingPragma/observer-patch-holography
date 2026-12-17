"""Freeze inner E and flux forecasts before receiving moving interior records."""

import json

import numpy as np

from .outer_echo import EDGES, OUTPUT
from .registration import HERE, digest

FILE = HERE / "inner_pilots.json"
PLAN = HERE / "inner_plan.json"
EPS = 3e-7
BAND = 256
SHOTS = 2**66


def means(tapes):
    x = np.array(tapes, dtype=object)
    if x.min() < 0 or x.max() > SHOTS:
        raise ValueError("Invalid sign count")
    return np.array(x - SHOTS // 2, float) * (2 * BAND / SHOTS)


def predict(held, obs):
    # On local copies stop after the specified write. A transfer on it
    # can affect the measured port directly, even at zero lag.
    cuts = []
    for n in range(1, 6):
        matrix = np.zeros((14, 17))
        for i, e in enumerate(EDGES):
            lag = n - obs["visits"][e]
            if lag < 0:
                continue
            diff = held[e[1]] - held[e[0]]
            matrix[:, i] = diff[lag + 1] - diff[lag]
            matrix[:, 8 + i] = diff[lag]
        s = n - obs["source_cut"]
        if s >= 0:
            matrix[:, 16] = held["full"][s] - held["P"][s]
        cuts.append(matrix)
    mat = np.stack(cuts)
    x = np.array(
        [obs[c][e] for c in ("integrated", "crossed") for e in EDGES]
        + [obs["fraction"]]
    )
    r = np.array(obs["radius"])
    result = {}
    for model in ("split", "instant", "no_source"):
        m = mat.copy()
        if model == "instant":
            m[:, :, :8] = 0
        if model == "no_source":
            m[:, :, 16] = 0
        # One parked arm, at most 3 transfer, 1.04 residence and
        # one strict fraction. Includes a further sign measurement.
        err = abs(m) @ r + 15 * EPS
        center = held["P"][1:] + m @ x
        result[model] = {"prediction": center.tolist(), "allowance": err.tolist()}
    return result


def make():
    blank = json.loads(FILE.read_bytes())
    exterior = json.loads(OUTPUT.read_bytes())
    assert blank["manifest_sha256"] == exterior["manifest_sha256"]
    assert blank["trials"] == SHOTS and blank["band"] == BAND
    held = {k: means(v) for k, v in blank["pilots"].items()}
    pred = {
        h: [predict(held, q) for q in data] for h, data in exterior["surveys"].items()
    }
    return {
        "manifest_sha256": blank["manifest_sha256"],
        "pilots": digest(FILE),
        "exterior": digest(OUTPUT),
        "labels": blank["labels"],
        "records": pred,
    }


if __name__ == "__main__":
    print(json.dumps(make(), separators=(",", ":")))
