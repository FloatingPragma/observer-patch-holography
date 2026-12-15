"""Two counterphased charged launches with the same signed current."""

import json
from math import acos, asin, cos, pi, sin, sqrt
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from ..row_30 import waves

OUT = Path(__file__).with_suffix(".json")


def tune(source, target):
    """Supply pitch from a zero-pitch return and a sharp transfer alone."""
    c0 = sqrt((5 * sum(source["records"][0]["returns"][0]) - 1) / 2)
    p = source["transfer"]

    def residual(k):
        omega = acos(c0 - p * (1 - cos(k)))
        return omega * sin(omega) - target * k * p * sin(k)

    return brentq(residual, 0, 0.1, xtol=1e-15)


def launch(s, ix, k, branch):
    """Internal ray for eigenangle -branch*omega. Charge hits, no phase readout."""

    def at(ray, n):
        x = np.zeros(10, complex)
        x[ix] = np.kron(np.exp(1j * (pi + k) * np.arange(-2, 3)), ray) / sqrt(5)
        return s.evolve(n, x)[ix]

    u = np.column_stack([at(ray, 2)[4:6] for ray in np.eye(2)]) * sqrt(5)
    u /= np.sqrt(np.linalg.det(u))
    if np.trace(u).real < 0:
        u *= -1
    z, vec = np.linalg.eig(u)
    ray = vec[:, np.argmin(branch * z.imag)]
    return [(abs(at(ray, n)[3:7]) ** 2).tolist() for n in (1, 2)]


def bounds(row, eps=waves.EPS):
    """Infer alpha from positive current at holder 1239 and independent fringes."""
    x, y = row["fringes"]
    a, b = row["hits"]
    v = 5 * (b[1] - a[1])
    raw = (5 * sum(row["returns"][1]) - 1) / 2
    if min(5 * x - 1, abs(5 * y - 1), 1 - abs(5 * y - 1)) <= 5 * eps or v <= 10 * eps:
        raise ValueError("pitch or current unresolved")
    if min(raw, 1 - raw) <= 7.5 * eps:
        raise ValueError("return unresolved")
    return [
        acos(sqrt(raw + sign * 7.5 * eps))
        / 2
        / (asin(abs(5 * y - 1) + sign * 5 * eps) * (v + sign * 10 * eps))
        for sign in (1, -1)
    ]


def trial(s, ix, k, branch):
    signed = k * branch
    row = dict(
        branch=branch,
        **waves.rates(s, ix, signed),
        hits=launch(s, ix, signed, branch),
    )
    return dict(**row, alpha=bounds(row))


def read():
    records = json.loads(Path(waves.__file__).with_suffix(".json").read_bytes())
    links = waves.wiring(False)
    assert records["manifest_sha256"] == waves.step.PIN
    runs = []
    for source in records["charged"]:
        f = source["f"]
        s, ix, ext = waves.short.alternating(links, f, waves.PATH)
        assert ext == source["external"]
        for r in (0.25, 0.5):
            target = r**-2 - 1
            k = tune(source, target)
            pair = [trial(s, ix, k, j) for j in (1, -1)]
            _, pick = pair
            omega = acos(sqrt((5 * sum(pick["returns"][1]) - 1) / 2)) / 2
            v = 5 * (pick["hits"][1][1] - pick["hits"][0][1])
            runs.append(
                dict(
                    f=f,
                    r=r,
                    target=target,
                    k=k,
                    omega=omega,
                    v=v,
                    carrier=omega / ((pi + k) * v),
                    pair=pair,
                )
            )
    return dict(
        manifest_sha256=waves.step.PIN,
        holders=list(waves.PATH),
        per_frequency_error=waves.EPS,
        runs=runs,
        angular_reading=None,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(read(), indent=2, allow_nan=False) + "\n")
