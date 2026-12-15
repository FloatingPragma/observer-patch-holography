"""Two phase tags on the charged guide and a separate conformal control."""

import json
from math import sqrt
from pathlib import Path

import numpy as np

from ..row_30 import waves

OUT = Path(__file__).with_suffix(".json")
RADII = (0.25, 0.5)


def arrivals(links, row):
    f = row["f"]
    s, ix, ext = waves.short.alternating(links, f, waves.PATH)
    assert ext == row["external"]
    # Listeners at left two, left one, right one and right two cells.
    indices = [1, 3, 6, 8]

    def stops(phase):
        launch = np.zeros(10, complex)
        launch[ix[4:6]] = np.array([1, phase]) / sqrt(2)
        return np.array(
            [abs(s.evolve(n, launch)[ix[indices]]) ** 2 for n in range(1, 5)]
        )

    plus, minus = stops(1j), stops(-1j)
    delta = plus - minus
    onset = np.argmax(np.abs(delta) > 0.05, axis=0) + 1
    c = sqrt((5 * sum(row["records"][0]["returns"][0]) - 1) / 2)
    p = row["transfer"]
    return dict(
        f=f,
        c=c,
        p=p,
        velocity_bound=sqrt(p),
        plus=plus.tolist(),
        minus=minus.tolist(),
        first_write=onset.tolist(),
        contrast=delta[onset - 1, np.arange(4)].tolist(),
    )


def warp(r):
    """Log-scale profile with zero value at both launch rings."""
    a, b = RADII
    u = (r - a) / (b - a)
    return (b - a) * u * (1 - u) * (128 / 7 * (1 - u) - 8 * u)


def ring(r, t):
    q = sqrt(1 - r * r)
    w = t / (r * (1 - 2 * r * r))
    f = q * (1 + w)
    rn = (-r * r / q**2 + w) / (1 + w)
    rt = w / (1 + w)
    return dict(
        r=r,
        t=t,
        radial_gain=f,
        A=f * (1 - rt),
        B=f * (rn - rt),
        null_slope=f * (rn - 1),
        coefficient=r * f * f * rn,
    )


def report():
    data = json.loads(Path(waves.__file__).with_suffix(".json").read_bytes())
    links = waves.wiring(False)
    assert data["manifest_sha256"] == waves.step.PIN
    return dict(
        manifest_sha256=waves.step.PIN,
        holders=list(waves.PATH),
        senders=list(waves.PATH[4:6]),
        receivers=[waves.PATH[j] for j in (1, 3, 6, 8)],
        phases=[arrivals(links, row) for row in data["charged"]],
        artificial_rings=[ring(r, t) for r in RADII for t in (-1 / 128, 0, 1 / 128)],
        physical_clock_calibration=None,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
