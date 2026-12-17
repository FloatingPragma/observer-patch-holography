"""Resolve all three signed electric components from calibrated charged excursions."""

import json
from fractions import Fraction as F
from math import asin, exp, sqrt

import numpy as np

from . import sky_bearing as bearing
from . import sky_orient as so
from .registration import HERE, digest

TAPES = HERE / "sky_normal_tapes.json"
ALPHA = 1 / 108
N = 2**52
ERR = 7.5e-8
FLOOR = 0.93
# Bound per reconstructed electric difference in thirds.
RADIUS = asin(2 * sqrt(2) * ERR / FLOOR) / ALPHA


def read(holder, P):
    vis = []

    def z(counts):
        xy = 2 * np.asarray(counts, float) / N - 1
        assert so.peak(xy) <= 1
        trial = xy[..., 0] + 1j * xy[..., 1]
        vis.extend(abs(trial).ravel().tolist())
        return trial

    def ratio(a, b, polarity):
        return -np.angle(z(a) / z(b)) / (2 * ALPHA * polarity)

    def projection(d):
        return np.linalg.solve(P, d.T).T

    H = P.mean(axis=0) / so.C
    results = {}
    seq = holder["stops"]
    pulse = []
    for prefix, q in (("", 1), ("out_", -1)):
        diff = np.array(
            [ratio(t[prefix + "pulse"], t[prefix + "base"], q) for t in seq]
        )
        neg = np.array(
            [ratio(t[prefix + "reverse"], t[prefix + "reverse_base"], q) for t in seq]
        )
        assert so.peak(diff + neg) < 2 * RADIUS
        pulse.append(diff)
        assert so.peak(diff) < 0.5
    assert so.peak(pulse[0] - pulse[1]) < 2 * RADIUS
    v = projection(pulse[0])
    normal = v @ H
    assert so.peak(normal) < RADIUS / so.C
    planar = v - np.outer(normal, H)
    # Use the first two nonblank stops.
    two = v[1:3]
    singular = np.linalg.svd(two, compute_uv=False)
    assert singular[1] > 0.0005
    _, _, vh = np.linalg.svd(two, full_matrices=True)
    aligned = abs(float(vh[-1] @ H))
    assert aligned > 0.999

    def absolute(values, index):
        q = 1 - 2 * index
        return ratio(values, holder["no_wait"][index], q) - q / 2

    here = seq[2]
    before = absolute(here["pulse"], 0)
    after = np.stack([absolute(test, 1) for test in here["deposits"]])
    control = after - before
    assert so.peak(control - np.eye(3)) < 2 * RADIUS
    deposit = projection(control) @ H
    assert min(vis) > FLOOR
    results.update(
        min_visibility=min(vis),
        aperture_settings=6 * (2 + 8 * len(seq) + 3),
        signed=pulse[0].tolist(),
        outward=pulse[1].tolist(),
        polarity_error=so.peak(pulse[0] - pulse[1]),
        max_normal=so.peak(normal),
        peak_plane=float(np.linalg.norm(planar, axis=1).max()),
        singular_values=singular.tolist(),
        axis_overlap=aligned,
        deposit_response=control.tolist(),
        deposit_normal=deposit.tolist(),
    )
    return results


def make():
    data = json.loads(TAPES.read_bytes())
    assert data["attempts"] == N and digest(bearing.TAPES) == data["input_sha256"]
    stock = json.loads(so.TAPES.read_bytes())
    assert (
        data["manifest_sha256"]
        == stock["manifest_sha256"]
        == digest(so.sky.cf.MANIFEST)
    )
    R, _ = so.axes(stock)
    outputs = {}
    for a, d in data["receivers"].items():
        local = stock["receivers"][a]
        assert list(map(int, local["peers"])) == d["peers"]
        outputs[a] = read(d, R[local["slots"]])

    # Compare the original field data only after registering the phase readout.
    source = json.loads(so.sky.TAPES.read_bytes())
    for a, info in outputs.items():
        local = stock["receivers"][a]
        original = source["cases"][local["case"]]["original"][a]
        exact = np.array([list(map(F, original[j])) for j in local["peers"]], object).T
        assert (exact.sum(axis=1) == 0).all()
        a0, b0 = exact[1:3]
        det = a0[0] * b0[1] - a0[1] * b0[0]
        assert det
        info["minor"] = str(det)
        info["error"] = max(
            so.peak(np.array(info[key]) - exact.astype(float))
            for key in ("signed", "outward")
        )
        assert info["error"] < RADIUS

    count = sum(x["aperture_settings"] for x in outputs.values())
    return {
        "manifest_sha256": data["manifest_sha256"],
        "input_sha256": digest(TAPES),
        "stock_sha256": digest(so.TAPES),
        "count": count,
        "allowance": RADIUS,
        "failure": 2 * count * exp(-2 * N * (ERR - 2e-12) ** 2),
        "receivers": outputs,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=2, sort_keys=True))
