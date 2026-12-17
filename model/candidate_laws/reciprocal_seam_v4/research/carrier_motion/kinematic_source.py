"""One free mark per copy. A hidden fair draw selects a launch contact.
Keep both contact populations fixed across detectors and stopping times.
"""

import json
from math import sqrt

import numpy as np

from . import arrival_source as source
from . import colour_aperture as ca
from .registration import HERE, digest

SEED = 202612158
PRESENCE = 2**25
N = (1 / 2, 0)
X = (1 / 2, 0.5)
Y = (1 / 2, 0.5j)
Z = (4 / 5, 0)
CASES = (
    (N, N),
    (N, X),
    (N, Y),
    (N, Z),
    (X, N),
    (Y, N),
    (Z, N),
    ((2 / 5, 0.3 - 0.2j), (3 / 5, 0.1 - 0.45j)),
    ((1 / 3, 0.4j), (2 / 3, -0.4)),
)
LAST = 24


def branches(terms, case):
    w, t = case
    phase = t / abs(t) if t != 0 else 1
    return source.mixture(terms, (w, sqrt(2) * abs(t), phase))


def experiment(terms, case, gen, grid):
    # The three alternate preparations of either link and the contact
    # draw have no labels at any of the receivers.
    waves = []
    weights = []
    for group, prep in zip(terms, case, strict=True):
        arms, prob = branches(group, prep)
        waves.extend(arms)
        weights.extend(prob / 2)
    weights = np.array(weights)
    assert abs(weights.sum() - 1) < 1e-13
    out = {}
    for bank, key in enumerate(("DF", "CG")):
        mask = np.isin(np.arange(7), source.WINDOWS[bank]).astype(float)
        readings = []
        for n in (3, 7):
            triple = []
            for u in ca.PROJECT:
                v = u * np.array([-1j, 1]) if bank else u
                rates = np.stack(
                    [ca.rates((wave, mask), grid, bank, n, v) for wave in waves]
                )
                triple.append(ca.draw(gen, weights @ rates))
            readings.append(triple)
        out[key] = readings
    for key, holder in (("E", 4), ("G", 6)):
        rates = np.array(
            [np.sum(abs(wave[3:, holder, :]) ** 2, axis=-1) for wave in waves]
        )
        p = (weights @ rates).round(10)
        out[key] = gen.binomial(PRESENCE, p).tolist()
    return out


def run():
    _, plant, _, grid, meta = ca.header()
    terms = [source.at_source(plant, site, LAST) for site in (4, 0)]
    gen = np.random.default_rng(SEED)
    return {
        "manifest_sha256": meta["manifest_sha256"],
        "registration_sha256": digest(ca.reply_chart.META),
        "corner_sha256": digest(HERE / "colour_aperture.json"),
        "seed": SEED,
        "mark_copies": ca.SAMPLES,
        "presence_copies": PRESENCE,
        "colour_writes": [3, 7],
        "presence_writes": list(range(3, LAST + 1)),
        "records": [experiment(terms, case, gen, grid) for case in CASES],
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
