"""A full tensor survey within one open patch. Geometric assumptions in README."""

import json
from fractions import Fraction as F
from math import atanh, sqrt
from pathlib import Path

import numpy as np

from ..sky import sky
from ..skyboost import filters, interval

HERE = Path(__file__).parent
R = F(3, 4)


def analysis(gentle):
    settings = list(filters.survey(gentle))
    rows = [f.normal for f in settings]
    a = np.array(
        [[u[i] * u[j] * (1 + (i != j)) for i, j in interval.MONOMIALS] for u in rows]
    )
    decoder = interval.inverse(a)
    assert (decoder @ a == np.eye(10)).all()
    norm = abs(decoder).sum(axis=1)
    return {
        "normals": [list(map(str, u)) for u in rows],
        "upper_tip_times": [
            atanh(float(R * u[0])) if R * u[0] < 1 else None for u in rows
        ],
        "inverse_norms": list(map(str, norm)),
        "sharp_bound": str(max(norm)),
        "diagonal_witness": list(
            map(str, a @ np.array([-1, 0, 0, 0, F(25, 7), 0, 0, F(25, 7), 0, F(25, 7)]))
        ),
    }


def chart(normal, point):
    g, *w = normal
    u = np.asarray(w, float)
    J = np.eye(3) + np.outer(u, u) / (1 + float(g))
    x = J @ point
    y = float(u @ point)
    h = sqrt(1 - point @ point)
    lapse2 = 1 - x @ x
    assert abs(lapse2 - (h * h - y * y)) < 1e-12 and lapse2 > 0
    return x, atanh(y / h)


def tangent(n):
    v = np.eye(3)[np.argmin(abs(n))]
    a = np.cross(n, v)
    a /= np.linalg.norm(a)
    return np.stack([a, np.cross(n, a)], axis=1)


def metric(x, j, t):
    lapse2 = 1 - x @ x
    return j.T @ (np.eye(3) + np.outer(x, x) / lapse2) @ j - lapse2 * np.outer(t, t)


def survey():
    # Independent numerical differences of the chart, without its analytic derivative.
    rng = np.random.default_rng(202612171254)
    worst = flat = 0
    for f in filters.survey(True):
        for radius in [0, 0.4, 0.75]:
            for _ in range(10):
                n = rng.normal(size=3)
                n /= np.linalg.norm(n)
                point = n * radius

                def full(x, normal=f.normal):
                    v, t = chart(normal, x)
                    return np.array([*v, t])

                h = 1e-5
                j = np.stack(
                    [
                        (full(point + d * h) - full(point - d * h)) / (2 * h)
                        for d in np.eye(3)
                    ],
                    axis=1,
                )
                target = np.eye(3) + np.outer(point, point) / (1 - radius**2)
                corrected = metric(full(point)[:3], j[:3], j[3])
                projected = metric(full(point)[:3], j[:3], np.zeros(3))
                worst = max(worst, float(abs(corrected - target).max()))
                flat = max(flat, float(abs(projected - target).max()))
    return {"max_entry_error": round(worst, 7), "max_without_time": round(flat, 6)}


def run():
    reg = sky.registration()
    raw = json.loads((HERE.parent / "skyboost/receipt.json").read_text())
    assert raw["source"]["manifest"] == reg["manifest"]
    readings = interval.certificate(raw["banks"]["gentle"], raw["N"])
    assert readings == raw["bounds"]["gentle"]
    limit = max(readings["gamma_upper"])
    assert R * limit < 1
    return {
        "manifest": reg["manifest"],
        "extract": reg["extract"],
        "OPH": analysis(False),
        "gentle": analysis(True),
        "measured_gamma_bound": limit,
        "failure_bound": raw["family_failure_bound"],
        "measured_max_tip_time_upper": atanh(float(R) * limit),
        "chart_differences": survey(),
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
