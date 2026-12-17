"""A third observer reads only the arrival of a free mark on the E,F path.

Observers in DF and CG measure both private filters. E sees neither filter.
An exposure gives one ternary outcome for each fresh colour trial, and
a binary presence record on each of E's fresh trials.
"""

import json
from math import sqrt

import numpy as np

from . import colour_aperture as ca
from .registration import HERE, digest

SEED = 202612157
WINDOWS = ((3, 5), (2, 6))
STOPS = tuple(range(3, 11))
# w is the E weight. The matched phase is the amplitude of E relative
# to F. eta gives the fraction of balanced coherent launches (0 to 1).
# Remaining launches use classical E or F with the stated total weight.
PANELS = (
    (15 / 31, 0, 1),
    (1 / 2, 3 / 4, 1),
    (1 / 2, 3 / 4, 1j),
    (1 / 3, 0, 1),
    (2 / 5, 3 / 4, (3 + 4j) / 5),
    (3 / 5, 1 / 2, (3 + 4j) / 5),
)


def at_source(plant, site=4, last=10, path=ca.PATH):
    a = ca.free(plant, site, 2, last, path)
    b = ca.free(plant, site + 1, 2, last, path)
    c = ca.free(plant, site + 1, 3, last, path)
    assert np.max(abs(b - c)) < 1e-12
    # One preparation contact, followed by a fixed rotation at F.
    # The E and F tags now have overlap 1/sqrt(2).
    first, second = ca.initial_branches(a[1], site)
    u = np.ones(2) / sqrt(2)
    col = ca.prepare_ray(u, 1)[:, 1]
    col = col * np.exp(-1j * np.angle(col[0]))
    assert np.max(abs(col - u)) < 1e-12
    # Phases on the occupied private subspace can be set with the P
    # pulse before rotating at F. The background is unchanged.
    x = np.stack((a, np.zeros_like(a)), axis=-1)
    y = np.stack((b * col[0], c * col[1]), axis=-1)
    return first, second, x, y


def mixture(terms, recipe):
    first, second, x, y = terms
    w, eta, phase = recipe
    assert min(w - eta / 2, 1 - w - eta / 2, eta) >= 0
    fired = ca.turn(0, np.angle(phase))[0, 0]
    z = first * fired * x + second * y
    # The random preparation label is never included in an outcome.
    return [z, x, y], np.array([eta, w - eta / 2, 1 - w - eta / 2])


def bench(terms, grid, bank, recipe, gen):
    waves, mix = mixture(terms, recipe)
    keep = np.isin(np.arange(7), WINDOWS[bank]).astype(float)
    rows = []
    for n in STOPS:
        trial = []
        for u in ca.PROJECT:
            # CG uses its own filter phase, a quarter turn relative to DF.
            v = u * np.array([-1j, 1]) if bank else u
            rates = [ca.rates((wave, keep), grid, bank, n, v) for wave in waves]
            trial.append(ca.draw(gen, mix @ rates))
        rows.append(trial)
    return rows


def local(terms, recipe, gen):
    # E counts the mark with the same projector on both private colours.
    waves, mix = mixture(terms, recipe)
    p = mix @ np.stack(
        [np.sum(abs(wave[list(STOPS), 4, :]) ** 2, axis=-1) for wave in waves]
    )
    hit = gen.binomial(ca.SAMPLES, p.round(10))
    return np.column_stack([hit, ca.SAMPLES - hit]).tolist()


def run():
    _, plant, _, grid, meta = ca.header()
    terms = at_source(plant)
    gen = np.random.default_rng(SEED)
    tags = ["a", "b", "c", "d", "u", "v"]
    banks = []
    for bank in range(2):
        banks.append(
            {
                tag: bench(terms, grid, bank, recipe, gen)
                for tag, recipe in zip(tags, PANELS, strict=True)
            }
        )
    local_rows = {
        tag: local(terms, recipe, gen) for tag, recipe in zip(tags, PANELS, strict=True)
    }
    return {
        "manifest_sha256": meta["manifest_sha256"],
        "registration_sha256": digest(ca.reply_chart.META),
        "receiver_calibration_sha256": digest(HERE / "colour_aperture.json"),
        "holders_A_to_G": meta["holders_A_to_G"],
        "copies": ca.SAMPLES,
        "seed": SEED,
        "matched_writes": list(STOPS),
        "observers": {
            "DF": banks[0],
            "CG": banks[1],
            "E": local_rows,
        },
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
