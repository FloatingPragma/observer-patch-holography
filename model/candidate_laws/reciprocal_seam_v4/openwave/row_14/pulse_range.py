"""Opposite central impulses on the full three-dimensional P launch family."""

from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import numpy as np

from . import relative_pulse as p

UNIT = 10**10
PAIRS = list(combinations(range(3), 2))


def probes(v):
    x = np.eye(3)
    launches = [*x] + [
        (x[j] + z * x[k]) / np.sqrt(2) for j, k in PAIRS for z in (1, 1j)
    ]
    return (abs(v @ np.array(launches).T) ** 2).sum(1)


def recover(bank):
    h = np.diag(bank[:3]).astype(complex)
    for i, (j, k) in enumerate(PAIRS):
        d = (bank[j] + bank[k]) / 2
        h[j, k] = bank[3 + 2 * i] - d + 1j * (d - bank[4 + 2 * i])
        h[k, j] = h[j, k].conjugate()
    return h / UNIT


def read(mounted=False):
    raw = Path(p.__file__).with_suffix(".json").read_bytes()
    prior = json.loads(raw)
    chart = p.e.m.route(12, mounted)
    manifest = p.e.m.source(mounted)[0]["manifest_sha256"]
    assert manifest == prior["manifest"] and all(
        prior[k] == v for k, v in chart.items()
    )
    assert p.bypass(chart, mounted) == prior["aperture_sha256"]
    data, spaces, ids = p.e.m.sector(12)
    x = p.e.setup(data, spaces, ids)[0][:, :, 3:].copy()
    run = p.advance(data, chart["layers"])
    run(x, 52)
    field = data[3][:, 5]
    rows = p.r.a.layouts(data, 1).ravel()
    weights = np.array(list(p.r.weights(data[3][rows]).values()))
    output = {}
    for name, s in (("plus", 1), ("minus", -1)):
        y = x * np.exp(-1j * ((field + s) ** 2 - field**2) / 108)[:, None, None]
        run(y, 12)
        scores = [p.observe(col, weights) for col in probes(y[rows]).T]
        run(y, 2)
        vals = {
            f"{key}_64": [g[key] for g in scores]
            for key in ("radius_gap", "broad_excess", "pass_rate")
        }
        vals["pass_rate_66"] = probes(y[rows]).sum(0)
        output[name] = {
            k: np.rint(np.array(v) * UNIT).astype(int).tolist() for k, v in vals.items()
        }
    return dict(
        manifest=manifest,
        **chart,
        relative_pulse_sha256=sha256(raw).hexdigest(),
        unit=UNIT,
        observations=output,
    )


if __name__ == "__main__":
    p.e.cli(read, __file__)
