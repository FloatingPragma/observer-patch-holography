"""Two-sided comparison in finite projections of the prepared scalar field."""

from hashlib import sha256
import json
from math import expm1, log, log1p, pi, sinh, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import quad

OUT = Path(__file__).with_suffix(".json")
SOURCE = OUT.with_name("null_beam.json")
STEP = 256


def radius(cov, waves):
    """Open symmetric positivity interval, in real coherent-amplitude coordinates."""
    w = np.linalg.solve(np.linalg.cholesky(cov), np.asarray(waves).T)
    signed = (w * [1, 1, -1]) @ w.T
    norm = np.max(np.abs(np.linalg.eigvalsh(signed)))
    return float(1 / norm) if norm else float("inf")


def band(j, scale):
    """Unit-width high-frequency control, with scale R^4 lambda^2."""

    def integral(f):
        return quad(
            lambda x: 4 * pi**2 * x * f(x) / sinh(pi * x) ** 2,
            j,
            j + 1,
            epsabs=0,
            epsrel=1e-11,
        )[0]

    b = integral(lambda x: 1)
    n = integral(lambda x: 1 / expm1(2 * pi * x)) / b
    power = scale * integral(lambda x: sqrt(1 + x * x)) ** 2 / (3 * b)
    return dict(start=j, power=power, occupation=n, radius=n / (2 * power))


def panel(arm):
    d = arm["one_mode"]
    p, i, ii = d["no_click"]
    power = -log(2 * i / p - (ii / p) ** 2) / (2 * p * d["strength"])
    n = 1 / p - 1
    slope = power * log1p(1 / n)
    limit = n / (2 * power)
    if not STEP < limit:
        raise ValueError("comparison outside positivity interval")
    flat = arm["flat_speed"]
    scale = arm["flat_radius"] ** 4 * (1 - flat) / (1 + flat)
    return dict(
        speed=arm["speed"],
        occupation=n,
        power=power,
        radius=limit,
        no_click=[p / sqrt(1 + 2 * p * t * power) for t in (-STEP, 0, STEP)],
        entropy_slope=slope,
        fraction=slope / arm["conditional_entropy"],
        higher_bands=[band(j, scale) for j in (1, 2, 4, 8, 16)],
    )


def report():
    raw = SOURCE.read_bytes()
    data = json.loads(raw)
    return dict(
        scope="Supplied finite mode preparations, conditional on ideal detector rates",
        source=SOURCE.name,
        sha256=sha256(raw).hexdigest(),
        manifest_sha256=data["manifest_sha256"],
        group=data["group"],
        settings=[-STEP, 0, STEP],
        arms=[panel(arm) for arm in data["arms"]],
        measured_area=None,
        verified_ceiling=None,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
