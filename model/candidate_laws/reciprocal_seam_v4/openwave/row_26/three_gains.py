"""Two independent response surveys and a joint contact entropy at Level 4."""

from fractions import Fraction
from hashlib import sha256
from itertools import islice
import json
from math import log
from pathlib import Path

import numpy as np

from . import contact_clock as c
from . import first_replies as f
from . import stationary_pair as s
from . import word_angles as w

OUT = Path(__file__).with_suffix(".json")
GAIN = log(2) / 6
PACK = f.pack


def fractions(a):
    """All equal, coherent, remainder on the reference."""
    same = 2 * (1 - 1 / a**2)
    coherent = 2 * same + 4 * (a - 1)
    return same, coherent, 1 - same - coherent


def prepare():
    ref, high, layers, _ = c.prepare()
    psi, erased = s.launch()
    same = np.zeros_like(ref)
    same[0, 0] = 1
    arms = dict(reference=ref, same=same, coherent=psi, erased=erased, high=high)
    for a in (Fraction(1001, 1000), Fraction(101, 100), Fraction(21, 20)):
        u, t, r = map(float, fractions(a))
        arms[str(a)] = u * same + t * psi + r * ref
    return arms, layers


def frames():
    rays = (x for x, _ in w.frame())
    for _ in range(4):
        u = np.array(list(islice(rays, 3))).conj()
        yield np.kron(np.kron(u, u), np.kron(u, np.kron(u, u)))


def contact(rho, frame):
    diagonal = (frame @ rho @ frame.conj().T).diagonal().real
    return c.split(c.words(diagonal))


def read():
    arms, layers = prepare()
    bases = list(frames())
    base = np.array([contact(arms["reference"], u) for u in bases])
    trials = {}
    for name, rho in arms.items():
        hits = f.probes(rho, layers, ages=2)
        forward, reverse = 6 * (hits[:, :, 1] - hits[:, :, 0])
        a = 1 / np.prod(forward[:2])
        volume = 1 / np.prod(reverse)
        other = 1 / np.sqrt(np.prod(forward[::2] * reverse[::2]))
        tables = np.array([contact(rho, u) for u in bases])
        linear = -np.sum((tables - base) * np.log(base)) / 4
        entropy = np.mean([c.entropy(t) - c.entropy(b) for t, b in zip(tables, base)])
        trials[name] = dict(
            blank_tag=PACK(hits),
            gains=PACK([forward, reverse]),
            area=PACK(a),
            volume=PACK(volume),
            reciprocal_area=PACK(other),
            entropy=PACK(entropy),
            linear=PACK(linear),
            residual=PACK(entropy + GAIN * (a - 1)),
        )
    return dict(
        chart=json.loads(c.OUT.read_bytes())["chart"],
        sources={
            p.name: sha256(p.read_bytes()).hexdigest()
            for p in [c.OUT, c.WITNESS, s.OUT, f.OUT]
        },
        trials=trials,
        unit=f.UNIT,
        proper_volume=None,
        proper_area=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
