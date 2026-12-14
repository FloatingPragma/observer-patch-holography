"""Compare one held echo with the existing cap sky without aligning the axes."""

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import triangle_echo as echo
from ..row_26 import cap_mix

OUT = Path(__file__).with_suffix(".json")
TARGETS = [39, 40, 41]
BIN = np.array([2, 4, 2])


def unit(v):
    return v / np.linalg.norm(v, axis=-1, keepdims=True)


def angles(v):
    a = unit(v)
    return np.degrees(
        np.arccos(np.clip([a[0] @ a[1], a[1] @ a[2], a[0] @ a[2]], -1, 1))
    )


def angular_coefficients(r, a, b):
    # Weight t>=0, sum t=1. For x=r.T@t, tan(angle)=|x|*(t@n)/(t@D@t).
    n = r @ np.cross(a, b)
    u, v = r @ a, r @ b
    d = (a @ b) * (r @ r.T) - (np.outer(u, v) + np.outer(v, u)) / 2
    return n, d


def cyclic(n, d):
    p = n[:, None, None] * d
    return p + p.transpose(1, 2, 0) + p.transpose(2, 0, 1)


def compare(r, targets):
    legs = [
        angular_coefficients(r, a, b)
        for a, b in zip(targets[:-1], targets[1:], strict=True)
    ]
    (n, d), (m, e) = legs
    assert min(d.min(), e.min()) > 0.05
    assert min(np.abs(n).min(), np.abs(m).min()) > 0.00094
    assert np.all(np.sign(n) == np.sign(m[0])) and np.all(np.sign(m) == np.sign(m[0]))
    margin = cyclic(abs(n), e) - 1.5 * cyclic(abs(m), d)
    assert margin.min() > 0.0002
    rows = {}
    for key, x in [("centroid", unit(r.sum(axis=0))), ("send", r[1])]:
        cos = targets @ x
        dist = np.arccos(cos)
        rays = targets - np.outer(cos, x)
        rows[key] = dict(
            degrees=angles(rays).round(6).tolist(),
            distances=dist.round(9).tolist(),
            one_way_scale_bracket=[
                round(float(np.max((BIN - 1) / (2 * dist))), 7),
                round(float(np.min(BIN / (2 * dist))), 7),
            ],
        )
    return dict(sites=rows, least_cubic=round(float(margin.min()), 10))


def read():
    src, g, _, _, _ = cap_mix.chart_data()
    raw = echo.OUT.read_bytes()
    obs = json.loads(raw)
    assert src == obs["source"]
    controls = obs["two_count_calibration"]
    main = obs["by_weight"]["1"]["echo"]["single"][0]
    returns = np.array(
        [
            [float(Fraction(y)) for y in x]
            for x in [controls["39"], main, controls["41"]]
        ]
    )
    local = returns @ np.array(obs["incidence"]).T
    sky = unit(g["axes"][:, :3])
    return dict(
        source=src,
        triangle_echo_sha256=sha256(raw).hexdigest(),
        aperture=obs["faces"],
        targets=TARGETS,
        round_trip_counts=BIN.tolist(),
        detector_degrees=angles(local).round(7).tolist(),
        **compare(sky[obs["faces"]], sky[TARGETS]),
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2, allow_nan=False))
