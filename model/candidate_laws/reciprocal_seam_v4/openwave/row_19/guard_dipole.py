"""One survey epoch with a central angular window or a guarded linear dipole."""

import json
from pathlib import Path

import numpy as np

from . import sky_dipole as d

OUT = Path(__file__).with_suffix(".json")
BINS = np.arange(347, 380)
SUPPORT = BINS[1:-1]
W = 1 / 8


def launch(pieces):
    """Use the signed tap trials. No angular integration in the reference moments."""
    g = np.zeros(len(SUPPORT))
    for shift, coefficient in pieces:
        idx, prim = d.sky.signs.shape(d.sky.WIDTH, d.N, shift / d.N)
        assert SUPPORT[0] <= idx[0] and idx[-1] <= SUPPORT[-1]
        g[idx - SUPPORT[0]] += coefficient * prim
    c, means = d.sky.signs.launch(SUPPORT, g, d.STOPS, d.sky.signs.blank())
    agreement = d.sky.signs.probabilities(c, means)["agree"]
    diff = d.N * np.convolve(g, [1, 0, -1]) / 2
    raw = [float(np.pi / d.N * (d.DATES[BINS] ** k @ (diff**2))) for k in (0, 1, 2)]
    return c, 2 * agreement - 1, raw


def survey(profile, w, epoch, alpha):
    """Score only the direction, stop and agreement. The shell is hidden."""
    p, x = np.mean([d.weights(w, r, epoch) for r in profile], axis=0)
    if alpha is not None:
        assert 0.5 <= alpha < 1
        # Unnormalized core mass is alpha times the mass under a narrower menu.
        core = np.mean([d.weights(alpha * w, r, epoch)[0] for r in profile], axis=0)
        return core - p, 4 * d.N**2 * epoch * w * len(profile) * alpha / (1 - alpha)
    weight = np.zeros_like(p)
    weight[BINS] = 1 / (52 * (epoch - d.DATES[BINS]))
    assert np.max(abs(weight * d.DATES)) < 1
    return x * weight, 4 * d.N**2 * epoch**2 * w**2 * 52 * len(profile)


def reading(source, profile, w=W, epoch=0.5, alpha=2 / 3):
    c, contrast, _ = source
    weight, scale = survey(profile, w, epoch, alpha)
    powers = (1, 2) if alpha is None else (0, 1, 2)
    rates = np.array([(1 + weight @ (d.DATES**k * contrast)) / 2 for k in powers])
    return dict(
        profile=profile,
        w=w,
        epoch=epoch,
        alpha=alpha,
        rates=rates.tolist(),
        inferred=(scale * (2 * rates - 1) / c**2).tolist(),
    )


def report():
    issued = []
    for pieces in ([(0, 1)], [(6, 1)], [(0, 1), (6, -0.75)]):
        source = launch(pieces)
        core = [
            reading(source, profile, w)
            for profile in d.sky.PROFILES.values()
            for w in d.RADII
        ]
        guard = [
            reading(source, profile, epoch=0.53, alpha=None)
            for profile in (*d.sky.PROFILES.values(), (1 / 32,))
        ]
        issued.append(
            dict(
                pieces=pieces,
                blank=source[0],
                one_copy=source[2],
                core=core,
                guard=guard,
                inner=reading(source, (1 / 16,), alpha=0.85),
                clipped=reading(source, (1 / 16,), alpha=0.5),
            )
        )
    return dict(
        scope="Computed signed trials on supplied isotropic delay menus. No inferred force.",
        N=d.N,
        trials=issued,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
