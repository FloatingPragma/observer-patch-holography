"""Compare the gain and the chord estimate on the very same eight preparations.

A single linear effect on two modes is an input. The first four trigger
frequencies set its coefficients. Neither a pulse nor a curvature enters.
"""

import json
from math import sqrt

import numpy as np

from .registration import HERE, digest

FILE = HERE / "six_cuts.json"
ETA = np.diag([-1.0, 1.0, 1.0, 1.0])


def gain(readings):
    data = np.array(readings)
    z = data[:4, 4:8]
    beta = np.linalg.solve(z, 2 * data[:4, 8])
    a, *_ = beta
    b = beta[1:]
    if a <= np.linalg.norm(b):
        raise ValueError("Every future ray must have positive gain")
    k = -beta @ ETA @ beta
    h = sqrt(k)
    # Rows of the tetrad are in the original delay coordinates.
    boost = np.eye(4)
    boost[0, 0] = a / h
    boost[1:, 0] = boost[0, 1:] = -b / h
    boost[1:, 1:] += np.outer(b, b) / (h * (h + a))
    assert np.max(abs(boost @ ETA @ boost.T - ETA)) < 1e-12
    assert np.max(abs(boost @ beta - [h, 0, 0, 0])) < 1e-12
    return beta, boost, k


def check(row):
    readings = np.array(row["input_words_and_calibration"])
    beta, boost, k = gain(readings)
    m = readings[:, 4:8]
    coords = np.linalg.solve(boost.T, m.T).T
    spare = abs(m[4:] @ beta - 2 * readings[4:, 8])
    # Allow the last reported decimal at both inputs and outputs.
    delta = 1e-12
    margin = np.linalg.svd(m[:4], compute_uv=False)[-1] - 4 * delta
    db = 4 * delta * (1 + np.linalg.norm(beta)) / margin
    dk = db * (2 * np.linalg.norm(beta) + db)
    x = m[:, None] - m
    t = (x @ ETA * x).sum(axis=2)
    d = t / np.outer(m @ beta, m @ beta)
    i, j = np.triu_indices(8, 1)
    obs = np.array(row["real_upper_triangle"])
    near = np.abs(1 / obs - d[i, j])
    return {
        "gain": beta.tolist(),
        "positive_margin": float(beta[0] - np.linalg.norm(beta[1:])),
        "rest_axes": boost.tolist(),
        "curvature": float(k),
        "rounding_error": float(dk),
        "largest_spare_error": float(max(spare)),
        "largest_chord_error": float(max(near)),
        "curvature_difference": float(row["readout"]["curvature"] - k),
        "flat_chart_scale_ratio": float(coords[7, 0] / coords[0, 0]),
    }


def resolution(panel, path, k):
    from . import six_cuts as s

    r = np.array(panel["input_words_and_calibration"])
    i, j = np.triu_indices(len(r), 1)
    out = []
    for n in (256, 512, 1024):
        w = np.array(
            [
                s.sky.sky_read(r[a], r[b], path, n=n).real
                for a, b in zip(i, j, strict=True)
            ]
        )
        if n == 1024:
            assert abs(w - panel["real_upper_triangle"]).max() < 2e-6
        d = np.zeros((len(r), len(r)))
        d[i, j] = d[j, i] = 1 / w
        result = s.infer(d)
        out.append(
            {
                "sweeps": n,
                "curvature": float(result["curvature"]),
                "minus_gain": float(result["curvature"] - k),
                "spare_chord_error": float(
                    abs(result["frames"][0]["held_chord_prediction"] - d[5, 6])
                ),
            }
        )
    return out


def make():
    from . import six_cuts as s

    data = json.loads(FILE.read_bytes())
    src = s.sky.guide
    path = src.ordered(src.tapes(src.HORIZON))
    fields = {f: check(row) for f, row in data["panels"].items()}
    for f, row in data["panels"].items():
        fields[f]["resolution"] = resolution(row, path, fields[f]["curvature"])
    return {
        "manifest_sha256": data["manifest_sha256"],
        "source_sha256": digest(FILE),
        "scope": "Gain calibration on the six-cut instrument. The clock correspondence remains a premise.",
        "fields": fields,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=2))
