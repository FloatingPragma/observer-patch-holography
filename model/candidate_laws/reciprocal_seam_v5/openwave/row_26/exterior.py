"""One clock outside the rim eliminates the unknown exterior curvature."""

import json
from fractions import Fraction as F
from math import sqrt

import numpy as np

from ...research.holography.common.settled.sky import balls, sky
from ...research.holography.common.settled.skytime import clock

SEED = 202612171231
Q = F(1, 2)
INNER = F(3, 4)
OUTER = F(7, 8)
PAIRS = 2**20


def mu(h):
    """h is squared clock ratio. No fitted background enters."""
    R = float(INNER) * sqrt(float(Q))
    s = float(OUTER) * sqrt(float(Q))
    return float(h * (1 - INNER**2) - (1 - OUTER**2)) / (2 * (s * s / R**3 - 1 / s))


def band(t):
    # All rates a in [1/4,1] have B=(1-a)^2/(2a) <= 9/8.
    # Var(K) <= M(1-a) + B*(1-a)/a <= 3M/4 + 27/8.
    n = t["pairs"]
    radius = sqrt(200 * (3 * n / 4 + 27 / 8))
    return ((t["ticks"] - radius - 9 / 8) / n, (t["ticks"] + radius) / n)


def run():
    rng = np.random.default_rng(SEED)
    records = []
    for word, r in zip(("01", "0001011"), (INNER, OUTER), strict=True):
        z, _, _ = balls.echo(word)
        assert abs(z - float(r)) < 1e-12
        data = clock.experiment(rng, float(Q), z, size=PAIRS)
        readings = clock.native(z)
        assert readings[:5] == readings[4:]
        records.append(
            {"word": word, "clock": data, "phase": readings, "band": band(data)}
        )
    a, b = records
    ratio = (b["clock"]["ticks"] / a["clock"]["ticks"]) ** 2
    low = (b["band"][0] / a["band"][1]) ** 2
    high = (b["band"][1] / a["band"][0]) ** 2
    static = (1 - OUTER**2) / (1 - INNER**2)
    isolated = (1 - INNER**3 / OUTER) / (1 - INNER**2)
    assert low < static < high < 1 < isolated
    assert mu(static) == 0
    return {
        "source": sky.registration()["manifest"],
        "extract": sky.registration()["extract"],
        "seed": SEED,
        "q": str(Q),
        "records": records,
        "rate_ratio_squared": ratio,
        "rate_ratio_band_squared": [low, high],
        "de_sitter": str(static),
        "zero_background": str(isolated),
        "apparent_mu": mu(ratio),
        "mu_band": [mu(low), mu(high)],
        "planted_mu_zero_background": mu(isolated),
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
