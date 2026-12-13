"""Predict two charge probabilities without using the electric zero or gap sign."""

import argparse
from hashlib import sha256
import json
from math import asin, sin, sqrt

import numpy as np
from scipy.linalg import expm

from . import intrinsic as det

# Applied field zero, extra destination cost in eighteenth units, opening sign.
CASES = dict(
    registered=(0, 0, 1), shifted=(-1, 0, 1), bias=(0, -1, 1), phase=(0, 0, -1)
)


def observe(j, zero, cost, sign, rival=False):
    s, ah = det.source(0, False, j + zero, False)
    gate = 1 - ah
    arms = np.eye(6)[:, [s.words.index(det.X), s.words.index(det.Y)]]
    staged = arms[s.swaps[gate]][s.swaps[ah]]
    lower = np.asarray(s.words)[:, 2] == 5
    extra = cost * lower / 18
    if rival:
        extra += (np.maximum(0, abs(np.asarray(s.fluxes)) - 3) ** 2).sum(axis=1) / 18
    h = s._generator(s.layers[gate]) + np.diag(extra)
    x, y = (expm(-1j * h) @ staged)[lower].T
    coherent = (y - sign * x) / sqrt(2)
    return dict(p=float(np.vdot(y, y).real), q=float(np.vdot(coherent, coherent).real))


def predict(left, middle):
    def ratio(pair):
        return (pair["q"] - 0.5) / pair["p"]

    r = ratio(middle)
    u = sqrt(1 + r**2)
    g = asin(sqrt(middle["p"]) * u) / u
    v = 2 * r - ratio(left)
    w = sqrt(1 + v**2)
    p = (sin(g * w) / w) ** 2
    return dict(p=p, q=0.5 + p * v)


def read():
    raw = (det.HERE / "long_13952.json").read_bytes()
    reports = json.loads(raw)
    anchor = reports["examples"][0]
    assert anchor["owners"] == [1442341204, 1442341236, 1442341207]
    assert (
        anchor["arrival"][0][2] == 0 and anchor["priority"][0] > anchor["priority"][1]
    )
    results = {}
    for name, config in CASES.items():
        calibration = [observe(j, *config) for j in (-1, 0)]
        forecast = predict(*calibration)
        seen = observe(1, *config)
        det.check(forecast, seen)
        det.check(calibration, [observe(j, *config, rival=True) for j in (-1, 0)])
        rival = observe(1, *config, rival=True)
        if name == "shifted":
            det.check(rival, seen)
        else:
            assert abs(seen["q"] - rival["q"]) > 0.017
        results[name] = dict(
            calibration=calibration, prediction=forecast, held=seen, rival=rival
        )
    for key in ("calibration", "held"):
        det.check(results["shifted"][key], results["bias"][key])
    return dict(
        manifest_sha256=reports["manifest_sha256"],
        source_sha256=sha256(raw).hexdigest(),
        owners=anchor["owners"],
        cases=results,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    data = read()
    path = det.HERE / "offset.json"
    if args.write:
        path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    det.check(data, json.loads(path.read_bytes()))
    print(
        "Held charge predictions",
        {k: v["prediction"] for k, v in data["cases"].items()},
    )
