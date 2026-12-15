"""Four count slopes for an initially round ball, with a transient calibration control."""

import json
from math import pi
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss

from . import diamond_capacity as archive

OUT = Path(__file__).with_suffix(".json")
WIDTH = 1 / 64


def shape(shell, interior, local_shell, local_interior):
    """Log derivatives at the reference. Each local record is a sample mean."""
    return shell - 2 * interior / 3 - local_shell / 2 + local_interior / 6


def nodes(low, high):
    u, w = leggauss(5)
    return low + (high - low) * (1 + u) / 2, w / 2


def little_diamond(span):
    """Integrate in the reference light cones of two comoving labels."""
    t, wt = nodes(0, span / 2)
    r, wr = nodes(0, 1)
    mu, wm = nodes(-1, 1)
    phi = np.arange(8) * pi / 4
    t = np.r_[t, -t]
    cap = span / 2 - np.abs(t)
    radius = cap[:, None] * r
    transverse = radius[:, :, None, None] * np.sqrt(1 - mu**2)[None, None, :, None]
    z = radius[:, :, None, None] * mu[None, None, :, None]
    dx = np.broadcast_arrays(
        t[:, None, None, None], transverse * np.cos(phi), transverse * np.sin(phi), z
    )
    weight = np.outer(np.r_[wt, wt] * cap**3, wr * r**2)
    weight = np.broadcast_to(
        weight[:, :, None, None] * wm[None, None, :, None], dx[0].shape
    )
    return [d.ravel() for d in dx], (weight / weight.sum()).ravel()


def density(time, x, y, z):
    """Derivative of the expected markers per dT d³x for the control."""
    r2 = x * x + y * y + z * z
    return -4 * ((1 + time) * r2 + (3 * z * z - r2) / 2)


def pair(span, shell):
    """Survey centered at T=0. The azimuth at each sample drops out by symmetry."""
    r, wr = nodes(*((1 - WIDTH, 1 + WIDTH) if shell else (0, 1)))
    mu, wm = nodes(-1, 1)
    (dt, dx, dy, dz), weights = little_diamond(span)
    large = local = 0.0
    for radius, w in zip(r, wr * r * r / (wr @ (r * r)), strict=True):
        for cosine, s in zip(mu, wm, strict=True):
            x, z = radius * np.sqrt(1 - cosine**2), radius * cosine
            large += w * s * density(0, x, 0, z)
            local += w * s * (weights @ density(dt, x + dx, dy, z + dz))
    return float(large), float(local)


def trial(span):
    shell, b = pair(span, True)
    interior, d = pair(span, False)
    return [shell, interior, b, d]


def report():
    counts = archive.report()
    spans = [2 * h for h in counts["half_lengths"]]
    b = [
        (24 * n / (pi * h**4)) ** 0.25
        for n, h in zip(counts["events"], spans, strict=True)
    ]
    rows = []
    for span in (1 / 4, 1 / 8):
        readings = trial(span)
        rows.append(
            dict(
                span=span,
                log_slopes=[round(x, 12) for x in readings],
                shape_slope=round(shape(*readings), 12),
            )
        )
    return {
        "primary": dict(
            spans=spans,
            events=counts["events"],
            centre_factor=[round(x, 12) for x in b],
        ),
        "synthetic": dict(shell_half_width=WIDTH, trials=rows),
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
