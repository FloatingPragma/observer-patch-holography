"""Make signed launch preparations from the V arrival calibrations alone.

The contact angle is used here to target points. It is absent from the
arrival detector. Neither preparation settings nor pilots go to the reader.
"""

import json
from math import sqrt

import numpy as np

from .registration import HERE, digest

PILOT = HERE / "port_turns.json"
EPS = 1.1e-9
G = 1 / sqrt(5)
GRAM = (1 + G) * np.eye(3) - G
L = 2 + 2 * G


def weights(x, q=0):
    a, b, c = x
    h = (x @ GRAM @ x - sum(x) + q) / L
    return np.array([1 - sum(x) - h, a + h, b - h, c, h])


def targets():
    o = np.ones(3) / 6
    yield "centre", o, o, 0
    for d, e in zip("uvw", np.eye(3) / 4, strict=True):
        yield "from_" + d, o + e, o, 0
        yield "to_" + d, o, o + e, 0
    start = np.array([5, 1, -1]) / 6
    step = -4 * (1 - G) / (17 - 15 * G)
    finish = np.array([1, 5, -1]) / 6 + step * np.array([5 / 3, 0, 1])
    yield "bend", start, finish, 0
    yield "extra", start, finish, 0.05


def calibration(data):
    assert data["attempts"] == 2**66 and data["terminal"] == "V"
    a = np.array(data["pilots"], float) / 2**65 - 1
    assert a.shape == (10, 10)
    assert abs(a[:5].sum(axis=0) - a[5:].sum(axis=0)).max() < 10 * EPS
    b = np.delete(a, 5, axis=0)
    assert np.linalg.svd(b, compute_uv=False)[-1] > 0.036 + 10 * EPS
    return b


def make():
    b = calibration(json.loads(PILOT.read_bytes()))
    launches = {}
    for name, x, y, q in targets():
        target = np.r_[weights(x), weights(y, q)[1:]]
        z = np.linalg.lstsq(b, target, rcond=None)[0]
        assert np.max(abs(b @ z - target)) < 1e-12
        z /= np.linalg.norm(z)
        launches[name] = z.reshape(2, 5).round(11).tolist()
    return {"pilot_sha256": digest(PILOT), "launches": launches}


if __name__ == "__main__":
    print(json.dumps(make(), indent=1))
