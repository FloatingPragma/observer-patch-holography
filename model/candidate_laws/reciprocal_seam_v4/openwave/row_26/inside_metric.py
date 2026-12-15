"""Local metric variations of a retarded scalar comparison on one background."""

import json
from math import factorial, sqrt
from pathlib import Path

import numpy as np

from . import two_tails as tails

OUT = Path(__file__).with_suffix(".json")
INPUT = tails.OUT
Q = (0, 1, -2, 4)
ORDER = 2
CENTRE = (tails.LATE + tails.EARLY) / 2
RADIUS = (tails.LATE - tails.EARLY) / 2
APERTURE = 1 / 256


def wave(poly, alpha):
    """Box_g on sum c A^j u^i where u=m−1/2, |grad A|^2=−1."""
    out = {}

    def add(j, i, c):
        if c:
            out[j, i] = out.get((j, i), 0.0) + c

    for (j, i), c in poly.items():
        add(j, i, c * j * (3 - j))
        add(j + 1, i - 1, c * 2 * alpha * i * (1 - j))
        add(j + 2, i - 2, -c * i * (i - 1))
    return out


def derivatives(v, alpha, a, dt, count=ORDER + 1):
    def read(poly):
        return sum(c * a**j * dt**i for (j, i), c in poly.items())

    dot = {k: 24 * c for k, c in v.items()}
    for k, c in wave(v, alpha).items():
        dot[k] = dot.get(k, 0.0) + 6 * c
    out = []
    for _ in range(count):
        out.append(read(dot))
        dot = wave(dot, alpha)
    return np.array(out)


def comparison(alpha, beta, mode, order=ORDER, first=tails.EARLY, last=tails.LATE):
    nodes, weights = np.polynomial.legendre.leggauss(16)
    gain = alpha * (first + last) / 2 + beta * (last - first) / 2 * nodes
    product = alpha**2 * first * last
    dt = (first + last) / 2 - CENTRE
    return sum(
        (p / 2) * product * derivatives(mode, alpha, x, dt, order + 1) / x**2
        for p, x in zip(weights, gain, strict=True)
    )


def endpoint_factor(alpha, beta, q, early, late):
    """Angular integral of A^(q-2) times the strictly positive endpoint gains."""
    lo = alpha * (early + late) / 2 - beta * (late - early) / 2
    hi = alpha * (early + late) / 2 + beta * (late - early) / 2
    if q == 1:
        integral = np.log(hi / lo) / (hi - lo)
    else:
        integral = (hi ** (q - 1) - lo ** (q - 1)) / ((q - 1) * (hi - lo))
    return float(alpha**2 * early * late * integral)


def report():
    data = json.loads(INPUT.read_bytes())
    if data["manifest_sha256"] != tails.pair.sha256(
        tails.pair.MANIFEST.read_bytes()
    ).hexdigest() or data["fields"] != [0, -1]:
        raise ValueError("wrong calibration")
    k, later = np.array([p["coefficients"] for p in data["panels"]]) / sqrt(
        data["reference_determinant"]
    )
    alpha, beta = k[0], np.linalg.norm(k[1:])
    if abs(alpha**2 - beta**2 - 1) > 1e-12:
        raise ValueError("wrong curvature scale")
    # The localized mixture is supported in this neighbourhood.
    delta = later - k
    gap = delta[0] * (CENTRE - 1 / 64) - np.linalg.norm(delta[1:]) / 8
    amin = alpha * (CENTRE - 1 / 64) - beta / 8
    amax = alpha * (CENTRE + 1 / 64) + beta / 8
    if gap <= 0 or not (0 < amin < amax < 1):
        raise ValueError("cannot realize positive trigger mixture")
    t = 0.01
    mixing_max = t * amax / gap * amin**-2
    if mixing_max >= 1:
        raise ValueError("trigger exceeds unit probability")
    modes = np.array([comparison(alpha, beta, {(q, 0): 1}) for q in Q])
    positive = np.array(
        [endpoint_factor(alpha, beta, q, tails.EARLY, tails.LATE) for q in Q]
    )
    eigenvalues = np.array([q * (3 - q) for q in Q])
    jets = np.array(
        [comparison(alpha, beta, {(0, 2 * i + 2): 1}) for i in range(ORDER + 1)]
    )
    diagonal = [
        6
        * (-1) ** (i + 1)
        * factorial(2 * i + 2)
        * endpoint_factor(alpha, beta, 2 * i + 2, tails.EARLY, tails.LATE)
        for i in range(ORDER + 1)
    ]
    return dict(
        calibration=INPUT.name,
        manifest_sha256=data["manifest_sha256"],
        source_group=data["group"],
        scope="Conditional predictions for local metric variations with unchanged endpoints",
        centre=CENTRE,
        radius=RADIUS,
        window_half_width=APERTURE,
        alpha=alpha,
        beta=beta,
        positive_trigger_gap=gap,
        maximum_mixture_weight=mixing_max,
        maximum_step=t,
        q=list(Q),
        eigenvalues=eigenvalues.tolist(),
        factors=positive.tolist(),
        predicted_slopes=modes.tolist(),
        slope_error_to_coefficient=np.abs(np.linalg.inv(modes[:-1]))
        .sum(axis=1)
        .tolist(),
        power_slopes=jets.tolist(),
        power_diagonal=diagonal,
        physical_metric_perturbation=None,
        observed_geometric_slopes=None,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
