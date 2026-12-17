"""Test the activation fraction as a paired four-volume reader."""

import json
from hashlib import sha256
from math import sqrt

import numpy as np

from ..cone import dipole as d


def logratio(count, total):
    width = sqrt(31 / (2 * total)) + 1e-12
    plus, minus = (count / total).T
    out = np.array([-width, 0.0, width])
    return np.log((plus[:, None] + out) / (minus[:, None] - out))


def linear_test(readings, source):
    # Inputs are lower, central and upper. Predict the oblique setting from Z,Y.
    u = source[:, 0]
    e = source[:, 1]
    points = np.vstack([0.8 * np.eye(3), d.V])
    s = np.sqrt(1 - (points**2).sum(axis=1))
    p = abs(points @ u)
    err = abs(points) @ e
    b = s[:, None] * np.column_stack([np.maximum(0, p - err), p, p + err]) ** 2
    # Use an enclosing interval, including possible correlations among entries.
    weight = (b[3] - b[2, ::-1]) / (b[1, ::-1] - b[2])
    assert min(b[1]) - max(b[2]) > 0 and min(weight) > 0
    z, y = readings[2], readings[1]
    predictors = np.array([(1 - w) * t + w * r for w in weight for t in z for r in y])
    predicted = np.array(
        [min(predictors), (1 - weight[1]) * z[1] + weight[1] * y[1], max(predictors)]
    )
    return {
        "weight": weight,
        "prediction": predicted,
        "residual": readings[3] - predicted[::-1],
    }


def recount():
    data = json.loads((d.ROOT / "dipole.json").read_text())
    manifest = d.ROOT / "../../../../../../cloud/receipts/level202-r13952/manifest.json"
    assert data["manifest"] == d.MANIFEST == sha256(manifest.read_bytes()).hexdigest()
    nominal = np.array([[0.6, 0.0], [0.8, 0.0], [0.0, 0.0]])
    measured = np.array(data["cases"]["sharp"]["sign_only"])[:3]
    out = {}
    for key in ("sharp", "reverse", "shuffle"):
        row = data["cases"][key]
        a = np.array(row["marks"], dtype=np.int64).sum(axis=(1, 3))
        n = 2 * data["admissions_per_bank"]
        assert a.shape == (4, 2, 3) and (a.sum(axis=2) == n).all()
        logs = logratio(a[:, :, :2].sum(axis=2), n)
        out[key] = {
            "four": logs,
            "measured": linear_test(logs, measured),
            "exact": linear_test(logs, nominal),
            "blank": linear_test(logratio(a[:, :, 2], n), measured),
        }
    return out


if __name__ == "__main__":
    for mode, table in recount().items():
        print(mode, table)
