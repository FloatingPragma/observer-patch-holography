"""Infer anonymous lags on prepared reciprocal colour paths from two complex readings."""

import json
from hashlib import sha256
from math import comb, sqrt
from pathlib import Path

import numpy as np

from ...openwave.row_28 import guide_current as guide
from .rail_circle import projective

HERE = Path(__file__).resolve().parent
EPS = 1e-9


def lag(A, B):
    """No gate number or elapsed time is supplied."""
    if not abs(B) > 0:
        raise ValueError("Missing second profile")
    z = -1j * A / B
    m = round(float(z.real))
    if abs(z - m) >= 0.5 or m < 1 or m == 2:
        raise ValueError("No signed lag in the calibrated family")
    return m + 1 if m % 2 else m - 1


def four(current, step):
    # Compare the three chords on repeated preparations, keeping the
    # central pair outside the fit to two endpoint lists.
    d = np.zeros((4, 4))
    for i in range(4):
        for j in range(i + 1, 4):
            d[i, j] = d[j, i] = abs(current[(j - i) * step]) ** (-0.5)
    y, scale, residual = projective(d)
    u = (d[0, 2] / d[0, 1]) ** 2
    v = 1 + d[0, 3] / d[0, 1]
    return {
        "ratio": float(u),
        "prediction": float(v),
        "ratio_excess": float(u / v - 1),
        "endpoint_chart": [float(x) for x in y],
        "interior_error": float(residual / (scale[1] * scale[2])),
    }


def make():
    raw = Path(guide.__file__).with_suffix(".json").read_bytes()
    ref = json.loads(raw)
    n = ref["maximum_sweeps"]
    # Replaying the registered preparation generates probabilities, not samples.
    allsigns = guide.tapes(n)
    sample = ref["sampled_sweeps"]
    np.testing.assert_allclose(
        allsigns[sample], ref["sign_plus_X_Y"], rtol=0, atol=6e-15
    )
    obs = guide.read(allsigns)[2:]
    # Supply only the terminal signs to the inverse, including on the shorter table.
    result = [lag(A, B) for A, B in obs]
    extracted = [lag(A, B) for A, B in guide.read(ref["sign_plus_X_Y"])[2:]]
    assert result == list(range(2, n + 1))
    assert extracted == sample[2:]
    # Explicit resolution for independent error bounds on each X,Y probability.
    eA = 4 * EPS
    eB = 4 * sqrt(2) * EPS
    m = n // 2
    lower = comb(2 * m, m) / (4**m * sqrt(2) * n)
    bound = (eA + n * eB) / (lower - eB)
    assert n == 770 and np.min(abs(obs[:, 1])) >= lower - 1e-12 and bound < 0.5
    for x, y in obs:
        for a, b in ((x, x), (x.conjugate(), y.conjugate())):
            try:
                lag(a, b)
            except ValueError:
                continue
            raise ValueError("A wrong phase convention or profile passed")
    W = guide.ordered(allsigns)
    return {
        "scope": "2a. Simulated terminal sign probabilities on two prepared open colour paths. Separate from the Level 202 G release. No elapsed time supplied by sweep number.",
        "guide_sha256": sha256(raw).hexdigest(),
        "source": {
            k: ref[k]
            for k in (
                "law",
                "preparation",
                "holders_per_path",
                "first_tap",
                "writes_per_sweep",
            )
        },
        "named_sign_lags": extracted,
        "replay_all_lags": [result[0], result[-1]],
        "number_recovered": len(result),
        "reversed_phase_rejected": len(result),
        "same_profile_rejected": len(result),
        "probability_tolerance": EPS,
        "second_magnitude_lower": lower,
        "worst_ratio_error_bound": bound,
        "equal_steps": {str(k): four(W, k) for k in (3, 4, 8, 16, 32, 64, 128, 256)},
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1))
