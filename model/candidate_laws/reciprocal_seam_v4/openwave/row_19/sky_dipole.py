"""A single-radius dipole from signed records, with a hidden source-shell draw."""

from functools import cache
import json
from pathlib import Path

import numpy as np

from . import sky_source as sky
from ..row_26 import single_stop as solo

OUT = Path(__file__).with_suffix(".json")
N = sky.N
STOPS = np.arange(sky.signs.guide.HORIZON + 1)
DATES = sky.signs.ORIGIN + STOPS / N
EDGES = sky.signs.ORIGIN + (np.arange(len(STOPS) + 1) - 0.5) / N
EPOCHS = (0.5 - 8 / N, 0.5 + 8 / N)
RADII = (1 / 16, 1 / 8, 3 / 16)


def integrate(v, w, r):
    """Cumulative uniform probability and first x moment for -wx+ry <= v."""
    if r == 0:
        x = np.clip(-v / w, -1, 1)
        return np.array([(1 - x) / 2, (1 - x * x) / 4])
    a = np.clip((-r - v) / w, -1, 1)
    b = np.clip((r - v) / w, -1, 1)
    # At fixed x the admissible fraction in y is affine across [a,b] and one above b.
    return np.array(
        [
            (1 - b ** (j + 1)) / (2 * (j + 1))
            + (
                (r + v) * (b ** (j + 1) - a ** (j + 1)) / (j + 1)
                + w * (b ** (j + 2) - a ** (j + 2)) / (j + 2)
            )
            / (4 * r)
            for j in (0, 1)
        ]
    )


@cache
def weights(w, r, epoch):
    assert EDGES[0] < epoch * (1 - w - r) and EDGES[-1] > epoch * (1 + w + r)
    return np.diff(integrate(EDGES / epoch - 1, w, r), axis=1)


@cache
def signs(shift):
    idx, g = sky.signs.shape(sky.WIDTH, N, shift)
    blank, mean = sky.signs.launch(idx, g, STOPS, sky.signs.blank())
    contrast = 2 * sky.signs.probabilities(blank, mean)["agree"] - 1
    return blank, contrast


def observation(profile, w, epoch, shift):
    blank, contrast = signs(shift)
    prob, x = np.mean([weights(w, r, epoch) for r in profile], axis=0)
    # The receiver only scores its recorded stop and sky cosine.
    return dict(
        epoch=epoch,
        blank=blank,
        scalar=float((1 + prob @ (DATES * contrast)) / 2),
        directed=float((1 + x @ (DATES * contrast)) / 2),
        no_clock=float((1 + x @ contrast) / 2),
    )


def read(data, key="directed"):
    return 4 * data["epoch"] ** 2 * N**2 * (2 * data[key] - 1) / data["blank"] ** 2


def compare(pair, key="directed"):
    a, b = pair
    slope = (read(b, key) - read(a, key)) / (b["epoch"] - a["epoch"])
    return dict(slope=slope, negative_intercept=a["epoch"] * slope - read(a, key))


def trial(shift):
    idx, g = solo.d.source(sky.WIDTH, ((round(N * shift), 1),))
    stamp = solo.d.STOPS[0]
    pilot = solo.measure(solo.packet(idx, g, stamp))
    m, e, p = solo.decode(pilot, sky.signs.ORIGIN + stamp / N)
    surveys = []
    for name, profile in sky.PROFILES.items():
        for w in RADII:
            pair = [observation(profile, w, epoch, shift) for epoch in EPOCHS]
            blind = compare(pair)
            surveys.append(
                dict(
                    profile=name,
                    w=w,
                    observations=pair,
                    directed=blind,
                    without_clock=compare(pair, "no_clock"),
                    inferred_E=len(profile) * w * w * blind["slope"],
                    inferred_P=len(profile) * w * w * blind["negative_intercept"],
                )
            )
    return dict(shift=shift, one_side=pilot, moments=[m, e, p], surveys=surveys)


def report():
    return dict(
        scope="Signed v4 guide comparisons. Supplied isotropic placements, label scale and angular apertures. No force or extra mass measured.",
        shells=sky.PROFILES,
        dates=EPOCHS,
        trials=[trial(0), trial(6 / N)],
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
