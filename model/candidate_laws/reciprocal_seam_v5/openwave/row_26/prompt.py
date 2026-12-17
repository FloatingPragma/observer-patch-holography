"""Earliest tagged round trip timed by the source pair on two World guides."""

import json
from fractions import Fraction
from pathlib import Path

import numpy as np

from .arrival import pair, survey

SEED = 202612171303
TRIALS = 2**20
OUT = Path(__file__).with_suffix(".json")


def prompt(layers, d, rng, phase=Fraction(0)):
    # Walk one native schedule, asking at every touching contact. Keep all
    # failed direct paths. Choosing the other side costs at least two more
    # moves to complete the round trip (or aborts the excursion).
    pos = time = 0
    mass = Fraction(1)
    remaining = TRIALS
    counts = [remaining]
    appointments = 0
    for side in (1, 0):
        for _ in range(d):
            # Incoming rightward on the outward arm, leftward on return.
            # Each turn asks for transmission, except reflection at d.
            first_at_mirror = pos == d
            enter_left = side == 1 or first_at_mirror
            # The optional relative amplitude i*phase is supplied only
            # immediately before the source's first visit.
            z = phase if time == 0 else Fraction(0)
            turn = pair((4, 0) if enter_left else (0, 4), 1, 1j * float(z))
            prob = turn if side else 1 - turn
            expected = (1 + z) ** 2 / (2 * (1 + z**2))
            assert abs(prob - expected) < 1e-14
            mass *= expected
            remaining = int(rng.binomial(remaining, prob))
            counts.append(remaining)
            nxt, dt = survey.next_at(layers, pos, side)
            assert nxt == pos + 2 * side - 1
            # Count appointments even while the signal is elsewhere.
            for i in range(time + 1, time + dt + 1):
                if 0 in layers[(survey.phase(layers, 0) + i) % len(layers)]:
                    appointments += 1
            pos, time = nxt, time + dt
    assert pos == 0 and time == appointments * len(layers)
    return {
        "range": d,
        "source_writes": appointments,
        "prompt_probability": str(mass),
        "survivors": counts,
    }


def run():
    rng = np.random.default_rng(SEED)
    result = {
        "source": survey.stream.PIN,
        "extension": survey.PIN,
        "attempts": TRIALS,
        "seed": SEED,
    }
    for name, (homes, ranks) in survey.sources().items():
        layers = survey.register(homes, ranks)
        result[name] = [prompt(layers, d, rng) for d in range(1, len(ranks))]
    return result


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
