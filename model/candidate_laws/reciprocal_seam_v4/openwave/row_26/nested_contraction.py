"""Finite entropies on the inner and outer v4 records, before geometry."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from . import history_entropy as h

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**8
EPS = 1e-5


def entropy(p, ranks):
    return -float(p @ np.log(p / ranks))


def calibrated(p, ranks, response):
    """First-order box bound with diagonal Hessian remainder."""
    delta = EPS * abs(response).sum(axis=0)
    assert np.all(p > delta)
    err = EPS * abs(response @ (np.log(p / ranks) + 1)).sum()
    err += 0.5 * (delta**2 / (p - delta)).sum()
    return dict(
        entropy=round(entropy(p, ranks) * UNIT), error=int(np.ceil(err * UNIT)) + 2
    )


def slope(a, b, ranks, t):
    return -float((b - a) @ np.log((a + t * (b - a)) / ranks))


def contrast(after, before):
    gain = after["entropy"] - before["entropy"]
    err = after["error"] + before["error"]
    return [gain - err, gain + err]


def read():
    src = json.loads(h.h.OUT.read_bytes())
    assert src["receiver"] == 481
    sr = h.h.family
    states, gates = sr.inputs()
    R, c = h.calibration()
    W = np.linalg.inv(R[:, h.STOPS])

    def decode(name):
        return np.array(src["trials"][name]["returns"]) / src["unit"]

    a, b = decode("reference"), decode("uniform")
    p, q = a[h.STOPS] @ W, b[h.STOPS] @ W
    ranks = np.rint(p * np.exp(c))
    assert sorted(ranks) == [15] * 5 + [21] + [24] * 4
    assert np.max(abs(p * np.exp(c) - ranks)) < 1e-6
    rows = []
    for t in [0, 0.01, 0.5, 1]:
        rho = (1 - t) * states["reference"] + t * states["uniform"]
        raw = h.h.signals(rho, gates)
        assert max(abs(raw - ((1 - t) * a + t * b))) < 1e-9
        outer = raw[h.STOPS] @ W
        inner = sr.branch_meter(rho)[1]
        assert abs(outer @ R[:, h.HOLD] - raw[h.HOLD]) < 1e-10
        rows.append(
            dict(
                percent=round(100 * t),
                inner_branches=h.encode(inner),
                returns=h.encode(raw[h.STOPS]),
                inner=calibrated(inner, sr.o.patch.RANKS, np.eye(3)),
                outer=calibrated(outer, ranks, W[1:]),
            )
        )
    for row in rows:
        for key in ("inner", "outer"):
            row[key]["change"] = contrast(row[key], rows[0][key])
    peak = brentq(lambda t: slope(p, q, ranks, t), 0, 1)
    return dict(
        chart=src["chart"],
        receiver=481,
        stops=h.STOPS,
        source_sha256=sha256(h.h.OUT.read_bytes()).hexdigest(),
        entropy_unit=UNIT,
        rate_unit=h.SCALE,
        rate_error=EPS,
        trials=rows,
        outer_peak_fraction=round(peak * UNIT),
        full_minus_half={
            key: contrast(rows[-1][key], rows[-2][key]) for key in ("inner", "outer")
        },
        measured_area=None,
        measured_proper_volume=None,
        measured_force=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
