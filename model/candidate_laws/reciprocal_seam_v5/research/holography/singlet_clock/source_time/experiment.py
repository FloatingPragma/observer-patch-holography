"""Fresh calibration, blinded charge returns and paired readings on the admitted trials."""

import numpy as np

from ...common.settled.skytime import clock
from .. import records, replay
from . import flight

N = 2**42
PAIRS = 2**20


def draw(rng, rates, trials=N):
    return rng.binomial(trials, np.round(rates, 13))


def prefix(rng, bias, conditional):
    """The first fixed block in one terminal bank also drives the paper's counter."""
    sign = rng.random((PAIRS, 2)) < (1+bias)/2
    fair = rng.random(sign.shape) < .5
    ticks, _, _ = clock.ticks(sign, fair)
    plus = int(sign.sum())
    charged = [int(draw(rng, conditional[i, 0, 0], n)) for i, n in enumerate((plus, 2*PAIRS-plus))]
    return dict(pairs=PAIRS, ticks=ticks, plus=plus, charged=charged)


def training(rng, sender, mark):
    effects = flight.questions(sender, mark, False)
    return [draw(rng, flight.probabilities(effects, axis)).tolist() for axis in flight.sky.AXES]


def scans(rng, sender, mark, setting, bias, axis, paired):
    adjusted = setting == "scaled"
    rate = np.sqrt(1-bias*bias) if adjusted else 1.
    trials = []
    for shifted in (False, True):
        effects = flight.questions(sender, mark, shifted, rate, copied=setting == "copied")
        conditional = flight.probabilities(effects, axis)
        p, q = conditional
        mixture = (p+q+bias*(p-q))/2
        n = np.full((2, 11), N, dtype=np.int64)
        joint = not shifted and paired is not None
        if joint:
            paired.update(prefix(rng, bias, conditional))
            n[0, 0] -= 2*PAIRS
        counts = draw(rng, mixture, n)
        if joint:
            counts[0, 0] += sum(paired["charged"])
        trials.append(counts.tolist())
    return trials


def experiment():
    rng = np.random.default_rng(16004237)
    trials = []
    for sender, mark in flight.SOURCES:
        for axis in flight.sky.AXES:
            for word in flight.shared.WORDS:
                for setting in ("ordinary", "scaled", "copied"):
                    paired = {} if setting == "ordinary" and (sender, mark) == (flight.D, 5) else None
                    counts = scans(rng, sender, mark, setting, flight.bias(word), axis, paired)
                    trials.append(dict(banks=counts, sender=sender, mark=mark, paired=paired,
                                       key=[word, axis, setting]))
    rng.shuffle(trials)
    registration = flight.sky.registration()
    return dict(manifest=registration["manifest"], extract=registration["extract"],
                homes=list(registration["homes"]), collider=replay.VERSION, copies=N,
                calibration=[dict(sender=s, mark=m, links=flight.reports(s, m),
                                  rates=training(rng, s, m)) for s, m in flight.SOURCES],
                trials=trials)


if __name__ == "__main__":
    records.save("source_time/counts.json", experiment())
