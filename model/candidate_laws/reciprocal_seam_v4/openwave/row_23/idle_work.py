"""One closed circulation. Read the lower at the end and predict the next switch."""

from itertools import pairwise
import json
from math import acos, hypot, sin, sqrt
from pathlib import Path

import networkx as nx
import numpy as np
from scipy.linalg import expm
from scipy.optimize import brentq

from . import pair_kick as pair

OUT = Path(__file__).with_suffix(".json")
DOSES = (-1, 0, 1, 2, -2, -3, 3)


def setup():
    links = pair.c.waves.wiring(False)
    s, pairs, _ = pair.guide(links, 0)
    g = nx.Graph(sorted(links))
    g.remove_edges_from(pair.EDGES)
    a, b = pair.EDGES[0]
    loop = [a] + nx.shortest_path(g, b, a)
    assert all(links[i, j] == links[j, i] > 0 for i, j in pairwise(loop))
    idx = s.edges.index((a, b))
    assert idx not in s.layers[1]
    return s, pairs, idx, loop


def estimate(rates, flip):
    """Use the first four terminal rates and an independent one-count flip."""
    minus, blank, plus, twice = rates[:4]
    if abs(plus - blank) < 1e-9:
        raise ValueError("no resolved contrast")
    c = ((twice - minus) / (plus - blank) - 1) / 2
    theta = acos(c)
    chi = theta / 54
    d = 4.5 * chi

    def transfer(g):
        w = hypot(g, d)
        return (g * sin(w) / w) ** 2

    g = brentq(lambda x: transfer(x) - flip, 0, 1.5)
    real = d * flip / g
    t = complex(real, -sqrt(flip * (1 - flip) - real**2))
    y = complex(
        (2 * blank - plus - minus) / (4 * (1 - c)), (minus - plus) / (4 * sin(theta))
    )
    dz = (np.exp(1j * theta * np.array(DOSES)) - 1) * y / t
    return dict(
        chi=chi,
        g=g,
        hits=(blank + 2 * (t * dz).real).tolist(),
        switch_change=(-2 * g * dz.real).tolist(),
    )


def report():
    s, pairs, idx, loop = setup()
    active, wait = [s._generator(layer) for layer in s.layers]
    a = expm(-1j * active)
    cut = np.array(s.fluxes)[:, idx]
    end = cut == 0
    assert np.array_equal(cut, [0 if i == 0 else 3 for i, _ in pairs])
    initial = [pairs.index((0, j)) for j in (10, 2, 1)]
    first = a[:, initial]
    flip = float(np.sum(abs(first[~end, 0]) ** 2))
    hits, odd = [], []
    for dose in DOSES:
        pulse = np.diag(((cut + 9 * dose) ** 2 - cut**2) / 108)
        stopped = expm(-1j * (wait + pulse)) @ first
        odd.append(np.sum(abs(stopped - stopped[s.swaps[idx]]) ** 2, axis=0) / 4)
        hits.append(np.sum(abs((a @ stopped)[end]) ** 2, axis=0))
    rows = []
    for col, launch in enumerate(initial):
        rates = np.array(hits)[:, col].tolist()
        rows.append(
            dict(
                launch=pairs[launch],
                end_after_three=rates,
                odd_after_two=np.array(odd)[:, col].tolist(),
                prediction=estimate(rates, flip) if col < 2 else None,
            )
        )

    # The controller inserts 27 additional units once, not a rate change.
    changed = (
        expm(-1j * (wait + np.diag(((cut + 54) ** 2 - cut**2) / 108))) @ first[:, 0]
    )
    return dict(
        scope="Calculated sharp trials. Relative B-to-A price in radians, no physical rest unit.",
        manifest_sha256=pair.c.waves.step.PIN,
        path=pair.PATH,
        pulse_circuit=loop,
        dose_in_nines=DOSES,
        first_flip=flip,
        rows=rows,
        extra_circulation_end_at_three=float(np.sum(abs((a @ changed)[end]) ** 2)),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
