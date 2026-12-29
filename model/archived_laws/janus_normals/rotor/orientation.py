"""Conditional entropy of the sender's last page, averaging over a fresh question."""

from itertools import product
from math import fsum, log

import numpy as np

from . import search
from .. import law


def entropy(mean):
    # At fixed verdict the two sign pairs are equally likely by pole reversal.
    return log(2)-fsum(p*log(p) for p in ((1+mean)/2, (1-mean)/2) if p > 0)


def compare(p, v):
    if v in (p, law.network.opp[p]):
        raise ValueError("Choose an oblique incoming answer")
    columns = law.V @ law.U.T
    weights = abs(columns).sum(axis=1)
    forward, backward = (columns@np.array([search.sign(p, v, j, h) for j in range(15)])/weights
                         for h in (1, -1))
    neutral = (forward+backward)/2
    assert np.max(abs(np.sort(forward)-np.sort(backward))) < 1e-13
    assert np.max(abs(forward-backward)) > .1
    assert abs(forward[v]-backward[v]) < 1e-13
    assert abs(forward[p]-backward[p]) < 1e-13
    return tuple(fsum(map(entropy, means))/12 for means in (forward, backward, neutral))


def bounds():
    cases = [compare(p, v) for p, v in product(law.PORTS, repeat=2)
             if v not in (p, law.network.opp[p])]
    return [(min(rows), max(rows)) for rows in zip(*cases, strict=True)]


if __name__ == "__main__":
    print(bounds())
