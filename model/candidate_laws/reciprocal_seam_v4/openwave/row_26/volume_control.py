"""A uniform spatial curvature control at the measured triple entropy slope."""

from hashlib import sha256
import json
from math import asin, log, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

from . import live_prompt, live_source, patch_charge as c

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**10


def radius(z):
    """Positive shell radius in units of the matched flat radius."""
    assert 0 <= z <= 0.154

    def volume(k):
        return quad(
            lambda x: 3 * x * x / sqrt(1 - 5 * z * x * x),
            0,
            k,
            epsabs=2e-14,
            epsrel=2e-14,
        )[0]

    return brentq(lambda k: volume(k) - 1, 0, 1, xtol=1e-14) if z else 1.0


def entropy(w):
    return -float(w @ np.log(w / c.RANKS))


def pair(p):
    return -p * log(p / 3) - (1 - p) * log((1 - p) / 6)


def read():
    s, weights = c.prepare()
    p0 = float(weights @ c.SPECTRUM)
    dp = 4 / 13 - p0
    a = 3 * dp / (1 + 3 * p0)
    base = 2 * s * dp / a
    files = [live_prompt.OUT, live_source.OUT]
    prompt, source = (json.loads(f.read_bytes()) for f in files)
    for j, name in enumerate(["reference", "uniform"]):
        p = p0 + j * dp
        trials = source["trials"][name]
        assert (
            np.max(abs(3 - 4 * np.array(trials["repeats"]) / source["unit"] - p))
            < 3e-10
        )
        for row in prompt["comparisons"]:
            assert (
                abs(row["launch_before_contact"][j] / prompt["unit"] - (1 + 3 * p) / 8)
                < 6e-13
            )
    rows = []
    for t in (0, 0.01, 0.5, 1):
        z = a * t
        k = radius(z)
        area = k * k
        proper = asin(sqrt(5 * z) * k) / sqrt(5 * z) if z else 1
        dh = entropy((1 - t) * weights + t * c.RANKS / 26) - entropy(weights)
        d_pair = pair(p0 + dp * t) - pair(p0)
        change = base * (area - 1)
        vals = dict(
            curvature=5 * z,
            area=area,
            proper_radius=proper,
            prompt_area=1 / (1 + z),
            indicator=base * area,
            triple_entropy_change=dh,
            triple_balance=change + dh,
            pair_balance=change / 2 + d_pair,
        )
        rows.append(
            dict(fraction=t, **{key: round(UNIT * val) for key, val in vals.items()})
        )
    return dict(
        inputs={f.name: sha256(f.read_bytes()).hexdigest() for f in files},
        zero_offset=True,
        unit=UNIT,
        contrast_slope=round(UNIT * a),
        reference_indicator=round(UNIT * base),
        trials=rows,
        measured_proper_area=None,
        measured_curvature=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
