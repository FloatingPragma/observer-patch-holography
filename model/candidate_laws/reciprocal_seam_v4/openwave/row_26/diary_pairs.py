"""Recover ten launch-pair side-bit rates from the third visit of a colour diary."""

from collections import Counter
from functools import cache
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path

import numpy as np

from . import diary as d
from . import stationary_pair as sp

OUT = Path(__file__).with_suffix(".json")
PAIRS = tuple(combinations(range(5), 2))
CHOICES = tuple(product((0, 1), repeat=2))
UNIT = 10**10


def pairs(step):
    return ((0, 1), (2, 3)) if step == 0 else ((1, 2), (3, 4))


def exchange(w, step, bits):
    v = list(w)
    for (i, j), flip in zip(pairs(step), bits, strict=True):
        if flip:
            v[i], v[j] = v[j], v[i]
    return tuple(v)


def reply(word, step, bits):
    """Project the two leaders, read the waiting colour and both side codes."""
    x = []
    for leader, (i, j), flip in zip((1, 3), pairs(step), bits, strict=True):
        x.extend((word[leader], 0 if word[i] == word[j] else 2 - flip))
    return (*x, word[4 * (1 - step)])


def labels(hist, stay=False):
    """Count label assignments using only recorded sides. No colours guessed."""
    weight = Counter({tuple(range(5)): 1})
    for t, (a, b) in enumerate(hist):
        updates = Counter()
        for w, n in weight.items():
            for coins in CHOICES:
                bits = tuple(
                    (j == 1) if j or stay else h
                    for j, h in zip((a, b), coins, strict=True)
                )
                updates[exchange(w, t % 2, bits)] += n
        weight = updates
    return weight


@cache
def allocate(history, stay=False):
    """Charge each answer to the possible original pairs, incl. all equalities."""
    count = np.zeros((10, 3), dtype=np.int64)
    last = history[-1]
    for w, n in labels(history[:-1], stay).items():
        for (i, j), code in zip(pairs((len(history) - 1) % 2), last, strict=True):
            pair = tuple(sorted((w[i], w[j])))
            count[PAIRS.index(pair), code] += n
    return count


def table(stay=False):
    """Numerator for each launch word, denominator 4^3 paths times 4^2 label coins."""
    data = np.zeros((243, 10, 3), dtype=np.int64)
    for j, word in enumerate(d.WORDS):
        for choices in product(CHOICES, repeat=3):
            hist = []
            current = word
            for step, bits in zip((0, 1, 0), choices, strict=True):
                hist.append(reply(current, step, bits)[1:4:2])
                current = exchange(current, step, bits)
            data[j] += allocate(tuple(hist), stay)
    return data


def law(rho):
    """One uniformly selected common basis for the entire trial."""
    k = np.arange(3)
    out = np.zeros(243)
    for frame in [np.eye(3)] + [
        np.exp(2j * np.pi * (j * k**2 + np.outer(k, k)) / 3) / np.sqrt(3) for j in k
    ]:
        u = np.kron(np.kron(frame, frame), np.kron(frame, np.kron(frame, frame)))
        out += (u.conj() @ rho @ u.T).diagonal().real / 4
    return out


def pack(x):
    return np.rint(np.asarray(x) * UNIT).astype(np.int64).tolist()


def read():
    calibration = json.loads(sp.OUT.read_bytes())
    ref, high, _, _ = d.clock.prepare()
    psi, erased = sp.launch()
    laws = {
        k: law(rho)
        for k, rho in dict(
            reference=ref, odd_pair=high, coherent=psi, erased=erased
        ).items()
    }
    laws["control"] = np.array([float(d.control(w)) for w in d.WORDS])
    laws["blank"] = np.ones(243) / 243
    matrix = table() / 1024
    trials = {}
    for key, dist in laws.items():
        cells = np.einsum("i,ijk->jk", dist, matrix)
        bits = cells[:, 1:].sum(axis=1)
        p = 2 * bits / cells.sum(axis=1) - 1
        odd, energy, pressure = sp.predict(
            p[PAIRS.index((0, 1))], p[PAIRS.index((2, 3))]
        )
        trials[key] = dict(
            visit_three=pack(cells),
            odd=pack(odd),
            energy=pack(energy),
            pressure=pack(pressure),
            pooled_rate_bits=pack(1 + p.mean()),
        )
    return dict(
        chart=calibration["chart"],
        sources={p.name: sha256(p.read_bytes()).hexdigest() for p in (d.OUT, sp.OUT)},
        unit=UNIT,
        pairs=[list(v) for v in PAIRS],
        order=["both", "swap", "stay"],
        trials=trials,
        proper_clock=None,
        proper_volume=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
