"""Independent source phases, fixed stations, direct returns and local clocks."""

import json
from fractions import Fraction
from pathlib import Path

import numpy as np

from . import arrival as a
from . import prompt

SEED = 202612171304
OUT = Path(__file__).with_suffix(".json")
N = prompt.TRIALS


def run():
    rng = np.random.default_rng(SEED)
    stay = [a.pair((j, 4), 1) for j in (0, 4)]
    empty = [1 - a.pair((j, 4), 2) for j in (0, 4)]
    data = {
        "source": a.survey.stream.PIN,
        "extension": a.survey.PIN,
        "attempts": N,
        "seed": SEED,
    }

    def station(layers, d, z):
        alpha = a.pair((4, 0), 1, 1j * float(z))
        low, high, writes = a.survey.excursion(layers, 0, d, True, limit=a.LIMIT)
        assert low <= Fraction(1, d) <= high and high - low < Fraction(1, 10**12)
        h = a.receiver(rng, float(low) * alpha, stay, empty, N)
        return {
            "clock": h["ticks"],
            "visits": writes,
            "transfer": h["two_visit_empty"],
            "hits": h["arrivals"],
            "direct": prompt.prompt(layers, d, rng, z),
        }

    guides = a.survey.sources()
    for key, (names, ranks) in guides.items():
        layers = a.survey.register(names, ranks)
        runs = {}
        for sign in (1, -1):
            z = Fraction(sign, 2)
            alpha = a.pair((4, 0), 1, 1j * float(z))
            release = int(rng.binomial(N, alpha))
            stations = [station(layers, d, z) for d in range(1, 5)]
            runs["plus" if sign == 1 else "minus"] = {
                "departures": release,
                "stations": stations,
            }
        data[key] = runs
    data["further"] = {
        key: station(a.survey.register(*pair), 6, Fraction(1, 2))
        for key, pair in guides.items()
    }
    return data


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
