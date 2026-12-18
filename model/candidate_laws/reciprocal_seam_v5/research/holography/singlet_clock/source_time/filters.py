"""Single-charge questions and independent two-neutral signs, per ready AC trial."""

from functools import lru_cache

import numpy as np

from ...common.settled.skysource import paired
from .. import records, replay
from ..dimer import guides
from . import experiment, flight


@lru_cache(maxsize=10)
def transmitted(word):
    """Collider columns on AC and CH, dropping only the helper-hit amplitude at each check."""
    table = guides.columns()
    v = np.eye(3, dtype=complex)[:, :2]
    two = np.stack((table[0, 4, 0], table[0, 0, 4][::-1]), axis=1)
    for letter in word:
        assert letter in "uhg"
        i = 0 if letter == "u" else 1
        for _ in range(3 if letter == "g" else 1):
            v[i:i+2] = two @ v[i:i+2]
        if letter != "u":
            v[2] = 0
    return v[:2]


def messages(word, axis, bias):
    m = transmitted(word)
    x, y = flight.poles(axis) @ m.T
    rho = ((1+bias)*np.outer(x, x.conj())+(1-bias)*np.outer(y, y.conj()))/2
    probes = []
    for changed in (False, True):
        effects = flight.questions(flight.D, 5, changed)
        probes.append(np.einsum("abij,ji->ab", effects, rho).real)
    return float(np.trace(rho).real), np.array(probes)


@lru_cache(maxsize=120)
def signs(word, axis, bias):
    direction = np.eye(3)[flight.sky.AXES.index(axis)]
    same, opposite = [paired.read_lines(word, 1., bias*direction, sign) for sign in (1, -1)]
    # A shared sign gives the same one-input density on either rail.
    linked = sum((1+s*bias)/2 * paired.read_lines(word, 1., s*direction, 1)
                 for s in (1, -1))
    return np.stack((same, opposite, linked))


def experiment_data():
    rng = np.random.default_rng(18056297)
    entrance = paired.entrance()
    results = []
    for name, word in paired.turns().items():
        for axis in flight.sky.AXES:
            for setting in flight.shared.WORDS:
                bias = flight.bias(setting)
                passed, rates = messages(word, axis, bias)
                pairs = []
                for p in signs(word, axis, bias):
                    probabilities = np.round(p, 13)
                    pairs.append(rng.multinomial(experiment.N, probabilities/probabilities.sum()).tolist())
                results.append(dict(passes=int(experiment.draw(rng, passed)),
                                    charge=experiment.draw(rng, rates).tolist(), pairs=pairs,
                                    key=[name, axis, setting]))
    rng.shuffle(results)
    return dict(collider=replay.VERSION, manifest=entrance["manifest"], extract=entrance["extract"],
                homes=list(entrance["homes"]), spare=entrance["U"], copies=experiment.N,
                links=flight.reports(flight.D, 5), rows=results)


if __name__ == "__main__":
    records.save("source_time/filters.json", experiment_data())
