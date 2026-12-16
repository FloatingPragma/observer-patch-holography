"""Blind signs across a sky. Can one observer separate two independent response gains?"""

import json
from math import fsum, pi
from pathlib import Path

import numpy as np

from . import mark_returns, signed_marks as signs, three_deadlines as echo

OUT = Path(__file__).with_suffix(".json")
RADII = (echo.INNER, 5 / 16, echo.MIDDLE, 7 / 16, echo.OUTER)


def sky(width, n, r, rate=signs.guide.RATE, shift=0, epoch=0.5):
    """A recorded comparison epoch. Choose direction, nearest tap count, no postselection."""
    centre = round(n * epoch)
    extent = round(centre * r)
    if (
        abs(n * epoch - centre) > 1e-9
        or extent != centre * r
        or 3 * n // 8 + round(n * (width + shift)) > signs.guide.HORIZON
        or centre - extent < n // 8
        or n % 8
        or n * shift != round(n * shift)
        or abs(centre - n // 2 - round(n * shift)) + extent + round(n * width)
        > signs.guide.HORIZON
    ):
        raise ValueError("need an aligned sky and a calibrated lag for every draw")
    k = np.arange(-extent, extent + 1)
    stops = k + centre - n // 8
    a, g = signs.shape(width, n, shift)
    c, m = signs.launch(a, g, stops, signs.blank(rate))
    p = signs.probabilities(c, m)["agree"]
    edges = np.r_[-1, (k[:-1] + 0.5) / extent, 1]
    uniform = np.diff(edges) / 2
    axial = np.diff(edges**3) / 2

    clock = signs.ORIGIN + stops / n
    weights = uniform * clock / epoch
    # The comparison is a rebooking of the same source-frame records.
    v = 0.6
    u = (edges + v) / (1 + v * edges)
    moved = np.diff(u) / 2

    def read(weights):
        # The calibrated angular laws have unit mass. Average the measured
        # excess first: rounding the half baseline before subtraction can
        # amplify one rounding error by n²/c² and produce negative power.
        if abs(fsum(weights) - 1.0) > 1e-13:
            raise ValueError("angular probabilities must sum to one")
        excess = fsum(weights * (2 * p - 1))
        return dict(agreement=(1 + excess) / 2, power=n * n * excess / c**2)

    return dict(
        radius=r,
        epoch=epoch,
        N=n,
        width=width,
        blank=c,
        first=int(stops[0]),
        last=int(stops[-1]),
        shift=shift,
        uniform=read(uniform),
        marked=dict(
            **read(weights), calibrated=(2 * epoch) ** 2 * read(weights)["power"]
        ),
        axial=read(axial),
        moved=pi * 2 * epoch**2 * float((moved * clock / epoch) @ signs.read(n, c, p)),
        corrected=pi
        * 2
        * epoch**2
        * float((moved * (uniform / moved) * clock / epoch) @ signs.read(n, c, p)),
        unpaired=pi / 2 * float(signs.read(n, c, (1 + (uniform @ m) ** 2) / 2)),
    )


def design(r, z):
    """Columns are log-rate responses to the equal, opposite and detector gains."""
    data = echo.contrast(r, z)
    j = z * np.arange(1, 4)
    target = np.array(data["probability_slope"]) / np.array(data["blank"])
    scale = 2 * echo.rim_threshold.price(r) * (j / np.tanh(j) - 1)
    return np.column_stack((target, scale, np.ones(3)))


def recover(r, z, frac):
    inv = np.linalg.inv(design(r, z))
    common, opposite, gain = inv @ frac
    return np.array([common + opposite, common - opposite, gain])


def mass(r, a, b):
    return b + (a - b) * r**2


def release(r, a, b):
    return a + 2 * (b - a) * r**2


def volume(u, v, a, b):
    return a + (b - a) / (echo.y(u) * echo.y(v))


def frames(r, a, b, boost):
    delta = a - b
    rho = 4 * delta / r
    return rho, rho - boost**2 * delta / r**3


def return_control():
    """Apply the independent inversion to the nearest late event at the blank booking."""
    z = 2 / 75
    r = echo.MIDDLE
    obs = mark_returns.report()["monitors"][-1]
    if obs["monitor"] != "hyperbolic lottery plus nearest at five":
        raise ValueError("wrong monitor")
    p = np.array(obs["blank"], float)
    frac = np.array(obs["slope"]) / p
    a, b, gain = recover(r, z, frac)
    return dict(
        blank=p.tolist(),
        log_slopes=frac.tolist(),
        apparent_rod=b,
        apparent_clock=a,
        apparent_gain=gain,
        tide_only=(a + b) / 2,
        frames=frames(r, a, b, 1),
        equal_response_test=float(frac[1] - frac[0]),
        expected_per_positive_unit=float(np.diff(design(r, z)[:, 0])[0]),
    )


def report():
    r, z = echo.MIDDLE, echo.ZMAX / 3
    mat = design(r, z)
    inv = np.column_stack([recover(r, z, c) for c in np.eye(3)])
    controls = []
    for a, b in ((1, 1), (2, 0), (0, 2), (1, -1), (0, 0)):
        obs = mat @ [(a + b) / 2, (a - b) / 2, 0.023]
        controls.append(
            dict(
                a=a,
                b=b,
                log_slopes=obs.tolist(),
                inferred=recover(r, z, obs).tolist(),
                frames=frames(r, a, b, 1),
                mass=[mass(x, a, b) for x in RADII],
                inward=[release(x, a, b) / x**2 for x in RADII],
                shell=volume(echo.INNER, echo.OUTER, a, b),
            )
        )
    return dict(
        scope="Sign simulations and a conditional two-coefficient metric. Gains are controls.",
        observations=[
            sky(b, n, x) for n in (960, 1280) for b in signs.p.WIDTHS for x in RADII
        ],
        epochs=[
            sky(signs.p.WIDTHS[0], 960, x, epoch=t) for x in RADII for t in (0.45, 0.55)
        ],
        translated=[
            sky(signs.p.WIDTHS[0], 960, x, shift=k / 32) for x in RADII for k in (-1, 1)
        ],
        frozen=sky(signs.p.WIDTHS[0], 960, r, 0),
        late_reply=return_control(),
        design=mat.tolist(),
        max_inverse_gain=np.abs(inv).sum(axis=1).tolist(),
        controls=controls,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
