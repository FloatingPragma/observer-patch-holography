"""Lowering the measured line with the charge-current probe and selected exits."""

from functools import cache
from itertools import combinations
import json
from math import log, sqrt

import numpy as np

from . import weak_moment as m

w = m.w
SEED = 79044661258041
SHOTS = 2**56
TRIPLES = np.array(list(combinations(range(12), 3)))
INDEX = np.zeros((12, 12, 12), dtype=int)
INDEX[tuple(TRIPLES.T)] = np.arange(len(TRIPLES))


def move(p):
    return INDEX[tuple(np.sort(p[TRIPLES], axis=1).T)]


def triple_sum():
    """Twice the internal price on unordered triples."""
    h = 30*np.eye(len(TRIPLES), dtype=int)
    for i, j in m.cur.EDGES:
        p = np.arange(12)
        p[i], p[j] = j, i
        h[np.arange(len(h)), move(p)] -= 1
    return h


@cache
def exits():
    """Launch and two addressed doublet readers on all 83,160 words."""
    words = m.angular.inventory()
    h, c, z = w.chamber()
    p = (c+(10*c-h@c)/sqrt(10))/60
    basis = np.linalg.eigh(p)[1][:, -4:]
    columns = np.repeat(z@basis, 126, axis=0)/sqrt(66*126)
    prob, start, _ = m.source.launch("prepared")
    weight = float(np.vdot(start, start).real)
    x = basis.T@start.real/sqrt(weight)
    values, v = np.linalg.eigh(triple_sum()/2)
    hit = (values > 3.2) & (values < 3.25)
    if hit.sum() != 3:
        raise ArithmeticError("Unexpected triple price")
    q = v[:, hit]
    g = w.ob.marker.geometry()[0]
    u = np.linalg.eigh(g)[1][:, -4:-1]
    i = np.nonzero(words == 1)[1]
    j, k = np.nonzero(words == 2)[1].reshape(-1, 2).T
    ds = np.nonzero(words == 3)[1].reshape(-1, 5).T

    def read(a, b, d):
        return q[INDEX[tuple(np.sort([a, b, d], axis=0))]]

    triple = sum(2*read(j, k, d)-read(i, j, d)-read(i, k, d) for d in ds)/sqrt(6300)
    port = (2*u[i]-u[j]-u[k])/sqrt(45360)
    return words, columns, x, prob*weight, float(values[hit][0]), np.column_stack([triple, port])


@cache
def edges():
    """Contract both signs of the real charge difference on every matched word."""
    words, columns, _, _, _, targets = exits()
    n = (words >= 2).astype(int)  # Both L and D.
    powers = 4**np.arange(12)
    keys = words@powers
    order = np.argsort(keys)
    out = []
    for i, j in m.cur.EDGES:
        dest = keys+(words[:, j]-words[:, i])*(powers[i]-powers[j])
        swap = order[np.searchsorted(keys[order], dest)]
        if not np.array_equal(keys[swap], dest):
            raise ArithmeticError("Missing swapped word")
        out.append(targets.T@((n[:, i]-n[:, j])[:, None]*columns[swap]))
    return np.array(out)


def transition(chart, pole):
    """Both lower channels. The same coherent address weights as the moment test."""
    row = m.cur.frames()[chart][pole]
    return np.einsum("i,ijk->jk", row, edges())/sqrt(8*30)


def store(amplitude):
    """A supplied energy-preserving completion for one selected transition."""
    u, d, vt = np.linalg.svd(amplitude, full_matrices=True)
    if d.max() > 1:
        raise ValueError("Gain exceeds one")
    stay = np.eye(4)+vt[:3].T@np.diag(np.sqrt(1-d*d)-1)@vt[:3]
    empty = u@np.diag(np.sqrt(1-d*d))@u.T
    return np.block([[stay, -amplitude.T], [amplitude, empty]])


def run():
    _, _, x, rate, k, _ = exits()
    rng = np.random.default_rng(SEED)
    settings = {}
    for pole in (0, 10):
        for chart, name in enumerate(("slow", "fast")):
            row = m.cur.frames()[chart][pole]
            contributions = np.einsum("i,ijk,k->ij", row, edges(), x)/sqrt(8*30)
            for marked in (False, True):
                parts = contributions if marked else contributions.sum(axis=0, keepdims=True)
                p = (parts**2).reshape(-1, 2, 3).sum(axis=(0, 2))
                ready = int(rng.binomial(SHOTS, rate))
                counts = rng.multinomial(ready, [*p, 1-p.sum()])
                settings[f"{name}_{pole}"+("_marked" if marked else "")] = dict(
                    ready=ready, triple_port_other=counts.tolist(), probabilities=p.tolist(),
                    radius=sqrt(log(64/.01)/(2*ready))+1e-10)
    return dict(seed=SEED, trials=SHOTS, source=rate, exits=[k, (5-sqrt(5))/2],
                settings=settings)


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, indent=2))
