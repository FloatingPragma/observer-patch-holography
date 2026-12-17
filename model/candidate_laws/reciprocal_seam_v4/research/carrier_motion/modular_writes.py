"""A single calibrated comparison and 27 checks on the earlier scalar records.

The registered delays fix a candidate correspondence, not a clock.
No trigger rate or held response sets an additional gain parameter.
"""

import json

import numpy as np

from . import six_cuts
from .registration import HERE, digest

ANCHORS = [1, 2, 3, 4, 7]


def compare(panel):
    table = np.array(panel["input_words_and_calibration"])
    x = table[:, 4:8]
    m = x[:, 0]
    w = np.array(panel["real_upper_triangle"])
    # Relative to the first setting, which centre and scale send it
    # to the other requested cuts? This uses only directional delays.
    scale = m[ANCHORS] / m[0]
    centres = (x[ANCHORS, 1:] - scale[:, None] * x[0, 1:]) / (scale[:, None] - 1)
    margin = np.min(m[:, None] - np.linalg.norm(x[:, None, 1:] + centres, axis=2))
    assert margin > 0.074
    assert np.linalg.svd(centres[:3] - centres[3], compute_uv=False)[-1] > 0.024
    i, j = np.triu_indices(len(x), 1)
    first = (i == 0) & (j == 7)
    q = (x[i] - x[j]) ** 2 @ [-1, 1, 1, 1]
    assert np.all(q < 0)
    free = 2 * table[:, 8]
    results = {}
    for name, h in (
        ("sixth", free),
        ("immediate", 2 * table[:, 9]),
        ("constant", np.ones(len(m))),
    ):
        # Change only the terminal setting. Same underlying guide in each case.
        u = h / free
        signal = w * u[i] * u[j]
        strengths = signal * q / (m[i] * m[j])
        (k,) = strengths[first]
        prediction = k * m[i] * m[j] / q
        results[name] = {
            "normalization": k,
            "relative_gain_error": max(abs(h / m / (h[0] / m[0]) - 1)),
            "worst_relative_error": max(abs(signal[~first] / prediction[~first] - 1)),
            "held_ratios": (strengths[~first] / k).tolist(),
        }
    return {
        "scales": scale.tolist(),
        "centres": centres.tolist(),
        "margin": margin,
        "detectors": results,
    }


def make():
    p = HERE / "six_cuts.json"
    data = json.loads(p.read_bytes())
    assert digest(six_cuts.MANIFEST) == data["manifest_sha256"] == six_cuts.PIN
    return {
        "input": digest(p),
        "manifest_sha256": six_cuts.PIN,
        "group": data["group"],
        "scope": "Reanalysis on previously available settings. Translations and dilation of a physical clock remain premises.",
        "normalizer": [0, 7],
        "panels": {k: compare(panel) for k, panel in data["panels"].items()},
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1))
