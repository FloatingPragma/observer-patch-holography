"""Cancel the one remaining wave gradient at fixed exchange, using just two pitches."""

from pathlib import Path
import json

import numpy as np
from scipy.optimize import brentq

from . import turn_medium as m
from ..row_23 import guide_price as price

OUT = Path(__file__).with_suffix(".json")
K1 = 0.5


def tune(c, p, b, target):
    def row(k):
        _, a, u, v = m.design([k], c, p)[0]
        z = u - b * v
        return (target - a) / z

    def residual(k):
        return row(k) - row(K1)

    ends = (2.5, 3.04)
    assert residual(ends[0]) > 0 > residual(ends[1])
    k2 = brentq(residual, *ends, xtol=1e-15)
    a = m.design([K1, k2], c, p)
    z = a[:, 2] - b * a[:, 3]
    assert min(z) > 0 and abs(z[1] - z[0]) > 1
    weights = np.array([z[1], -z[0]]) / (z[1] - z[0])
    got = weights @ a
    assert abs(got[1] - target) < 1e-11 and abs(got[2] - b * got[3]) < 1e-12
    return dict(
        pitches=[K1, k2],
        weights=weights.tolist(),
        retained=float(got[3]),
        offsets=[float(residual(t)) for t in ends],
    )


def report():
    source = json.loads(m.OUT.read_bytes())
    assert source["manifest_sha256"] == m.waves.step.PIN
    links = m.waves.wiring(False)
    runs = []
    for setting in source["runs"]:
        field, c, p = setting["field"], setting["c"], setting["p"]
        s, ix, _ = m.waves.short.alternating(links, field, m.waves.PATH)
        b = price.calibrated(c, p)
        rows = [dict(target=h, **tune(c, p, b, h)) for h in (15, 3)]
        measured = [
            m.reading(s, ix, k, c, p) for k in [K1] + [x["pitches"][1] for x in rows]
        ]
        runs.append(dict(field=field, b=b, pairs=rows, measurements=measured))
    return dict(
        manifest_sha256=source["manifest_sha256"],
        holders=source["holders"],
        runs=runs,
        measured_angles=None,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
