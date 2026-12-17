"""Infer a signed transfer at each visit before consulting either survey.

The reader has no launch phases, transition amplitudes or later station
signs. Sum the incoming less the outgoing transfers, starting at B. Each
receiver then uses its own four stations to locate the four centres.
"""

import json
from itertools import combinations_with_replacement

import numpy as np

from . import focus_source as src
from . import joined_motion as joint
from . import joined_range as r
from .focus_reading import clock
from .registration import HERE, digest

RAW = HERE / "free_currents.json"
FORECAST = HERE / "free_forecast.json"
CUTS = [1, 6, 11, 16]
PAIRS = list(combinations_with_replacement(range(4), 2))
EPS = 6e-7
ERR = 7e-6
N = 2**48


def mean(n):
    k = np.asarray(n)
    assert np.issubdtype(k.dtype, np.integer) and k.min() >= 0 and k.max() <= N
    return k * (2 / N) - 1


def currents(counts):
    layers = json.loads((HERE / "end_map.json").read_bytes())["layers"]
    order = [(t, e) for t in range(1, 16) for e in layers[t % 5]]
    visits = counts["visits"]
    assert [(t, e) for t, e, *_ in visits] == order and len(order) == 24
    g = mean(counts["idle"])
    assert g > 0.18 + EPS
    w = np.eye(9)[r.NAMES.index("B")]
    cuts = [w.copy()]
    flow = []
    for _, edge, plus, minus in visits:
        j = (mean(plus) - mean(minus)) / (2 * g)
        assert abs(j) < 1 and EPS * (1 + abs(j)) / (g - EPS) < ERR
        a, b = joint.index(edge)
        w[a] -= j
        w[b] += j
        flow.append(j)
        if len(flow) % 8 == 0:
            cuts.append(w.copy())
    cuts = np.array(cuts)
    assert abs(cuts.sum(axis=1) - 1).max() < 1e-12
    assert abs(cuts).sum(axis=1).max() < 1.2
    return g, np.array(flow), cuts


def make():
    data = json.loads(RAW.read_bytes())
    pilot = json.loads(src.PILOT.read_bytes())
    for k in (
        "run",
        "release",
        "seed",
        "manifest_sha256",
        "registration_sha256",
        "holders",
    ):
        assert data[k] == pilot[k]
    assert data["attempts"] == N and data["cuts"] == CUTS and data["launch"] == "B"
    reports = {l: currents(data["receivers"][l]) for l in "CD"}
    d = src.matrix()
    _, dt = clock()
    out = {}
    for (l, anchors), duration in zip(src.ANCHORS.items(), dt, strict=True):
        g, j, w = reports[l]
        x = joint.points(d, anchors, d)
        p = w @ x
        v = np.diff(p, axis=0) / duration
        s = w @ d @ w.T
        out[l] = {
            "anchors": anchors,
            "gain": g,
            "currents": j.tolist(),
            "site": w.tolist(),
            "station": (w @ d).tolist(),
            "copy": [s[i, k] for i, k in PAIRS],
            "centres": p.tolist(),
            "interval": duration,
            "velocities": v.tolist(),
        }
    return {
        "manifest_sha256": data["manifest_sha256"],
        "currents_sha256": digest(RAW),
        "ruler_sha256": digest(r.PLAN),
        "cuts": CUTS,
        "forecast": out,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1))
