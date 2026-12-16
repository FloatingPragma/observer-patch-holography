"""Estimate a source bearing in the supplied sky chart, without its placement labels."""

from functools import cache
import json
from math import asin, degrees, sqrt
from pathlib import Path

import numpy as np

from . import signed_marks as signs

OUT = Path(__file__).with_suffix(".json")
N, M, R = 960, 0.5, 1 / 32
TETRA = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]]) / sqrt(3)
SITES = R * np.vstack([TETRA, -TETRA, [2, 0, 0]])
DIRECTION = np.array([2, -3, 6]) / 7
EPS = 1e-8


@cache
def taps(shift):
    idx, g = signs.shape(1 / 80, N, shift / N)
    i = np.arange(signs.guide.HORIZON + 1)
    blank, means = signs.launch(idx, g, i, signs.blank())
    positive = signs.probabilities(blank, means)["agree"]
    labels = signs.ORIGIN + i / N
    return blank, labels * (2 * positive - 1)


def observe(centre, shift, sites=SITES, gain=1.0):
    """Only the supplied delay controller knows centre. Uniform directions give uniform delays."""
    blank, weights = taps(shift)
    radius = np.linalg.norm(sites - centre, axis=1)[:, None]
    edges = signs.ORIGIN + (np.arange(weights.size + 1) - 0.5) / N
    assert edges[0] < M - radius.max() and edges[-1] > M + radius.max()
    mass = np.diff(np.clip((edges - M) / radius, -1, 1), axis=1) / 2
    yes = (1 + gain * (mass @ weights)) / 2
    return dict(blank=blank, yes=yes.tolist())


def power(obs):
    return 4 * N**2 * (2 * np.asarray(obs["yes"]) - 1) / obs["blank"] ** 2


def exterior(s):
    return R * (1 + sqrt(1 - s * s)) / s


def infer(four):
    z = four ** (-2)
    a, v = z.mean(), -3 * (z @ TETRA) / 4
    b = np.linalg.norm(v)
    ratio = b / a
    if not 1e-10 < ratio < 1:
        raise ValueError("No resolved bearing for an exterior source")
    dist = exterior(ratio)
    return dist * v / b, sqrt((dist**2 + R**2) / a)


def predict(centre, amplitude, blank):
    u = amplitude / np.linalg.norm(SITES[4:] - centre, axis=1)
    return (1 + u * blank**2 / (4 * N**2)) / 2


def precision(yes):
    # Uniform absolute error per yes probability, common gain.
    x = 2 * np.asarray(yes) - 1
    delta = (1 - 2 * EPS / min(x)) ** -2 - 1
    pos, _ = infer(x)
    dist = np.linalg.norm(pos)
    k = 2 * dist * R / (dist**2 + R**2)
    lo, hi = (k - 3 * delta) / (1 + delta), (k + 3 * delta) / (1 - delta)
    assert 0 < lo < hi < 1
    return dict(
        angle_deg=degrees(asin(3 * delta / k)),
        distance_interval=[exterior(hi), exterior(lo)],
    )


def branch(yes):
    """Sign of the extra-radius comparison and absolute margin error in units of a."""
    x = 2 * np.asarray(yes) - 1
    z = x ** (-2)
    a = z[:4].mean()
    vx = -3 * (z[:4] @ TETRA[:, 0]) / 4
    delta = (1 - 2 * EPS / min(x)) ** -2 - 1
    return dict(value=(z[-1] + 2 * vx) / a - 2.5, error=delta * (z[-1] / a + 8.5))


def trial(a, d, shift):
    source = d * DIRECTION
    b = observe(source, shift)
    centre, amplitude = infer(power(b)[:4])
    predicted = predict(centre, amplitude, b["blank"])
    dist = np.linalg.norm(centre)
    cross = R * power(a)[0] * amplitude / dist
    image = observe((R / d) ** 2 * source, shift, gain=R / d)
    return dict(
        placement=source.tolist(),
        shift=shift,
        b=b,
        inferred_centre=centre.tolist(),
        inferred_amplitude=amplitude,
        held=predicted.tolist(),
        overlap=cross,
        gradient=(cross * centre / dist**2).tolist(),
        same_rim_control=image["yes"],
        reversed=observe(-source, shift)["yes"][:4],
        precision=precision(b["yes"][:4]),
        ninth=branch(b["yes"]),
        ninth_control=branch(image["yes"]),
    )


def report():
    a = observe(np.zeros(3), 0, SITES[:1])
    return dict(
        scope="Prepared signed paths. Chart distances and inverse-square gradient of the overlap only.",
        sweeps=N,
        epoch=M,
        settings=SITES.tolist(),
        rate_error=EPS,
        a=a,
        trials=[
            trial(a, d, shift) for d, shift in [(1 / 16, 0), (1 / 8, 0), (1 / 8, 6)]
        ],
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
