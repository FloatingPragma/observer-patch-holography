"""Distributional prediction for the face clock using load marks and bearings."""

import argparse
from collections import defaultdict
from hashlib import sha256
import json
from math import log, sqrt
from pathlib import Path

import numpy as np
from scipy.stats import binom

from . import flight, rim_field as field, rim_trial

END = np.array([0, 4, 16, 64])


def histogram(counts, near, thin):
    """Individual contributions to the two five-bin histograms."""
    n = len(counts)
    cdf = (
        binom.cdf(END, counts[:, None], 5 / 13)
        if thin
        else (counts[:, None] <= END).astype(float)
    )
    cells = np.diff(cdf, axis=1, prepend=0.0, append=1.0)
    return np.column_stack([cells * side[:, None] for side in (~near, near)])


def groups(pages, face):
    """The forecast uses a projection with face counts omitted."""
    result = defaultdict(list)
    for name, pair, target, clocks in pages:
        s = int(field.distances()[tuple(pair)])
        x = field.cosines(pair)[target]
        assert abs(x) < 1e-12 or abs(x) > 1e-9
        result[f"{name}/{s}"].append(
            (x > 1e-10, clocks[0], *(clocks[1:] if face else []))
        )
    return {k: np.array(v) for k, v in result.items()}


def predict(panels):
    out = {}
    for k, data in panels.items():
        assert data.shape[1] == 2
        near = data[:, 0].astype(bool)
        out[k] = dict(
            n=len(data),
            estimate=histogram(data[:, 1], near, True).mean(axis=0).tolist(),
            control=histogram(data[:, 1], near, False).mean(axis=0).tolist(),
        )
    return out


def evaluate(panels, forecast):
    assert set(panels) == set(forecast)
    rows = {}
    for k, data in panels.items():
        n = len(data)
        assert n == forecast[k]["n"] and data.shape[1] == 3
        near = data[:, 0].astype(bool)
        actual = histogram(data[:, 2], near, False)
        predicted = histogram(data[:, 1], near, True)
        np.testing.assert_allclose(
            predicted.mean(axis=0), forecast[k]["estimate"], atol=1e-12, rtol=0
        )
        control = histogram(data[:, 1], near, False)
        np.testing.assert_allclose(
            control.mean(axis=0), forecast[k]["control"], atol=1e-12, rtol=0
        )
        delta = actual - predicted
        rows[k] = dict(
            actual=actual.mean(axis=0).tolist(),
            max_diff=float(np.abs(delta.mean(axis=0)).max()),
            se=(delta.std(axis=0, ddof=1) / sqrt(n)).tolist(),
            max_control=float(np.abs((actual - control).mean(axis=0)).max()),
            radius=sqrt(2 * log(60 / 0.05) / n),
        )
    return rows


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("base", type=Path)
    p.add_argument("action", choices=("seal", "score"))
    args = p.parse_args()
    base = args.base
    data = json.loads((base / "deeper.json").read_bytes())["deeper"]
    assert (
        data["manifest"]
        == sha256((base / "deeper" / "manifest.json").read_bytes()).hexdigest()
    )
    rows = data["records"]
    assert [(n, int(field.distances()[tuple(p)])) for n, p, _, _ in rows] == [
        (name, s) for name, _, s, _ in rim_trial.designs()
    ]
    outfile = base / "timing.json"
    if args.action == "seal":
        result = predict(groups(rows, False))
        with outfile.open("xb") as f:
            f.write(flight.encode(dict(manifest=data["manifest"], forecast=result)))
        print(sha256(outfile.read_bytes()).hexdigest())
    else:
        stored = json.loads(outfile.read_bytes())
        assert stored["manifest"] == data["manifest"]
        print(json.dumps(evaluate(groups(rows, True), stored["forecast"]), indent=2))
