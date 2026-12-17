"""Two controls invisible to real colour comparisons on the four stops."""

import json

import numpy as np

from .port_prepare import PILOT, calibration
from .registration import HERE, digest


def make():
    b = calibration(json.loads(PILOT.read_bytes()))
    x = np.array(
        json.loads((HERE / "port_prepare.json").read_bytes())["launches"]["bend"]
    ).ravel()
    a = b[:5].sum(axis=0)
    n = np.r_[-a[5:], a[:5]]
    n /= np.linalg.norm(n)
    assert np.linalg.norm(b @ n) < 2e-8 and abs(n @ x) < 2e-8
    x -= n * (n @ x)
    x /= np.linalg.norm(x)
    launches = {
        k: ((x + sign * n) / np.sqrt(2)).reshape(2, 5).round(11).tolist()
        for k, sign in [("plus", 1), ("minus", -1)]
    }
    return {"pilot_sha256": digest(PILOT), "launches": launches}


if __name__ == "__main__":
    print(json.dumps(make(), indent=1))
