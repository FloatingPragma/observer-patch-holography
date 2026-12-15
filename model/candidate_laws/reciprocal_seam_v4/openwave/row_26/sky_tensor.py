"""Which first-order directional responses can keep a stationary exterior?"""

import json
from math import pi
from pathlib import Path

import numpy as np

from . import signed_marks as sign
from . import six_marks

OUT = Path(__file__).with_suffix(".json")
N = 960
EPOCHS = (0.45, 0.5, 0.55)
RADII = (0.25, 0.375, 0.5)


def moments(width, shift):
    times, rec = sign.trials(width, N, shift)
    s = sign.ORIGIN + times / N
    m = pi / N * sign.read(N, rec["blank_chance"], rec["agree"])
    return np.array([m @ s**j for j in range(3)])


def survey(width, shift, t, r):
    """Full cosine bins, weighted by 1, cosine and cosine squared before averaging."""
    epoch = round(t * N)
    span = round(epoch * r)
    if epoch / N != t or not span == epoch * r:
        raise ValueError("unaligned angular grid")
    stops = epoch + np.arange(-span, span + 1) - N // 8
    a, g = sign.shape(width, N, shift)
    if not (0 <= stops[0] < a[0] - 1 and a[-1] + 1 < stops[-1] <= sign.guide.HORIZON):
        raise ValueError("insufficient coverage for this pulse")
    c, amplitude = sign.launch(a, g, stops, sign.blank())
    agreement = sign.probabilities(c, amplitude)["agree"]
    power = 2 * pi * t**2 * sign.read(N, c, agreement)
    mu = -np.arange(-span, span + 1) / span
    edges = np.r_[1, (mu[1:] + mu[:-1]) / 2, -1]
    weights = np.array([-np.diff(edges**i) / (2 * i) for i in (1, 2, 3)])
    return dict(
        epoch=t,
        radius=r,
        stops=[int(stops[0]), int(stops[-1])],
        moments=(weights @ power).tolist(),
        energy=r * (weights[0] @ power) - r * r * (weights[1] @ power),
    )


def mass_row(mom, t, r):
    """Coefficient row for a,b,c,d, in horizon units."""
    L, E, H = mom
    mu = t * L
    return np.array(
        [r * r * mu, (1 - 2 * r * r) * mu, mu - E, (2 - r * r) * mu - 3 * E + H / t]
    )


def five(mom):
    """Three comparisons at Inner, two at Outer, one check at Middle."""

    def change(t, r):
        return mass_row(mom, t, r) - mass_row(mom, EPOCHS[1], r)

    a, b, c = EPOCHS
    u, w, v = RADII
    contrasts = np.array([change(a, u), change(c, u), change(c, v)])
    # Choose the unit b=1 before checking the held contrasts.
    ix = [0, 2, 3]
    inv = np.linalg.inv(contrasts[:, ix])
    weights = np.insert(-inv @ contrasts[:, 1], 1, 1.0)
    checks = np.array([change(a, v), change(a, w), change(c, w)]) @ weights
    # d-only control hidden on two epochs, otherwise free.
    slope = mom[2] / (mom[0] * a * b)
    twin = np.array([1.0, 0.0, slope - 2, 1.0])
    return dict(
        contrasts=contrasts.tolist(),
        coefficients=weights.tolist(),
        held=checks.tolist(),
        inverse_max=float(np.max(np.abs(inv).sum(axis=1))),
        twin=twin.tolist(),
        twin_delta=[float(change(t, w) @ twin) for t in (a, c)],
    )


def report():
    tests = []
    for width, shift in (
        (1 / 80, 0),
        (1 / 160, 0),
        (1 / 80, -1 / 32),
        (1 / 80, 1 / 32),
    ):
        mom = moments(width, shift)
        aperture, _ = six_marks.infer(six_marks.from_launch(N, width, shift))
        full = mom.copy()
        full[2] += mom[0] / (12 * N**2)
        data = [survey(width, shift, t, r) for r in RADII for t in EPOCHS]
        tests.append(
            dict(
                width=width,
                shift=shift,
                centre=mom.tolist(),
                aperture=aperture.tolist(),
                corrected=full.tolist(),
                surveys=data,
                geometric_control=five(full),
            )
        )
    return dict(
        scope="Signed v4 comparisons. The geometric responses are conditional calculations.",
        sweeps_per_unit=N,
        launches=tests,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
