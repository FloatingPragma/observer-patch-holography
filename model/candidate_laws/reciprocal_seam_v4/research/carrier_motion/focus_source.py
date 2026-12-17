"""Choose the five input amplitudes from C's calibration records.

The family uses a measured zero of a comparison with a second copy.
The two readers never receive the amplitudes, patterns or desired weights.
"""

import json
from math import exp

import numpy as np
from sympy import Matrix

from . import joined_range as r
from .registration import HERE, digest

PILOT = HERE / "focus_calibration.json"
PROGRAM = HERE / "focus_program.json"
SITES = "ABCDF"
CUTS = (1, 6)
ROWS = [r.NAMES.index(i) for i in SITES]
ANCHORS = {"C": "BACF", "D": "GDHI"}
# Relative sign patterns at A,C,D,F with the compensating amount at B.
# Chosen for resolved separation and sufficient intensity at C.
PATTERNS = [(6, 1, -1, 0), (4, 2, 0, -1), (2, 1, -1, 2), (1, -1, -2, 1)]
CASES = [(0, 0), (1, 0), (2, 0), (3, 0), (0, 1), (0, 2), (0, 3)]
IMPULSE = 64
PILOT_ERROR = 0.0015


def measure():
    data = json.loads(PILOT.read_bytes())
    assert (
        data["cuts"] == list(CUTS) and data["receipt"] == 11 and data["receiver"] == "C"
    )
    assert data["support"] == SITES and data["attempts"] == 2**26
    hits = np.array(data["signs"])
    raw = 2 * hits / data["attempts"] - 1
    assert raw.shape == (10, 10)
    least = float(np.linalg.svd(raw, compute_uv=False)[-1])
    assert least > 0.056 > 10 * PILOT_ERROR
    a = np.rint(raw * IMPULSE).astype(int)
    err = float(abs(raw - a / IMPULSE).max())
    assert err < PILOT_ERROR < 0.5 / IMPULSE
    assert 200 * exp(-(2**25) * (PILOT_ERROR - 1e-10) ** 2) < 1e-29
    det = int(Matrix(a.tolist()).det())
    assert det == 2**15 * 13**6
    return a / IMPULSE, {
        "determinant_times_64_to_ten": det,
        "max_entry_error": err,
        "least_measured": least,
    }


def matrix():
    # The local stations have the same identified ranges on both surveys.
    plan = json.loads(r.PLAN.read_bytes())
    assert (
        digest(r.PLAN)
        == "7254577f8af22063e1731668b2b4b5ee3273b453d23349918c86f37ae3273fea"
    )
    assert json.loads(PILOT.read_bytes())["manifest_sha256"] == plan["manifest_sha256"]
    a, b = [r.squared(plan["surveys"][s]["squared"]) for s in r.SIDES]
    assert np.array_equal(a, b) and a.max() < 16
    return a


def select(d, pattern, setting=None):
    # Start at B. Find the nonzero root of the self comparison along
    # a direction of total contrast zero. No coordinates are required.
    a, c, l, f = pattern
    v = np.array([a, -sum(pattern), c, l, f], dtype=float)
    e = np.eye(5)[1]
    if setting is None:
        setting = -2 * (e @ d @ v) / (v @ d @ v)
    return e + setting * v


def inverse(t, w1, w6):
    # Normalize the total complex transition to the reference ray before
    # normalizing the launch itself. The unused real response at A on
    # the second cut follows from preservation of the total.
    a = np.linalg.solve(t, np.r_[w1, w6[1:], 0.0])
    u = a[:5] + 1j * a[5:]
    return u / np.linalg.norm(u)


def make():
    t, checks = measure()
    d = matrix()[np.ix_(ROWS, ROWS)]
    w = [select(d, s) for s in PATTERNS]
    assert all(abs(p @ d @ p) < 1e-12 for p in w)
    pairs = [(w[j], w[k]) for j, k in CASES]
    # A rational gain of 1/4 in place of the nonzero root is deliberately
    # out of focus. Keep that trial in the report.
    pairs.append((select(d, PATTERNS[1], 0.25), w[0]))
    launches = []
    for a, b in pairs:
        state = inverse(t, a, b)
        launches.append(
            np.rint(2**42 * np.stack([state.real, state.imag]))
            .astype(np.int64)
            .tolist()
        )
    return {
        "manifest_sha256": json.loads(PILOT.read_bytes())["manifest_sha256"],
        "pilot_sha256": digest(PILOT),
        "ruler_sha256": digest(r.PLAN),
        "matrix_times_64": np.rint(t * 64).astype(int).tolist(),
        **checks,
        "support": SITES,
        "scale": 2**42,
        "cuts": list(CUTS),
        "launches": launches,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1))
