"""First contact action and entropy on disjoint copies of the fork."""

import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from . import fork as f

OUT = Path(__file__).with_name("fork_action.json")
G = np.pi / 4


def record(a):
    return f.law.LOADS[a], f.law.Q[a]


def first_actions(label):
    """First unequal pairs, read on stopping just after each specified contact."""
    pos, v, _ = f.release(label)
    sec = f.law.Sector(f.EDGES, dict(enumerate([4, 0, 0, 0, label])), [0] * 4)
    rates, terms, link = [], [], []
    for layer in sec.layers:
        link.append((np.array(sec.fluxes).T ** 2 / 108) @ abs(v) ** 2)
        after = expm(-1j * sec._generator(layer)) @ v
        for j in layer:
            # Independent action calculation at entry, never used by a detector.
            k = (sec._generator([j]) - np.diag(sec.electric)) / G
            terms.append(np.diag(v.conj().T @ k @ v).real)
            i, t = f.EDGES[j]
            unequal = [record(w[i]) != record(w[t]) for w in sec.words]
            rates.append(np.sum(abs(after[unequal]) ** 2, axis=0))
        if layer == (0,):
            escape = np.sum(abs(after[pos != f.E]) ** 2, axis=0)
        v = after
    assert np.max(abs(np.array(terms) - rates)) < 2e-14
    assert np.max(np.ptp(link, axis=-1)) < 2e-14
    assert np.ptp(escape) < 2e-14
    return np.array(rates), float(escape[0])


def predicted(p):
    b = (1 - p) / 2
    return np.array(
        [
            [1] * 4,
            [1, 1, p, p],
            [b + p * p, 1 - b, p * p, 1],
            [b + p * (1 - p), 1 - b, 1, p * (1 - p)],
        ]
    )


def weights(p):
    denom = p * (1 - p) * (1 + 2 * p * p)
    r = 1 - p + 2 * p * p
    return np.array([-(r * p * p + 1 - p), 0, r, 1 - p]) / denom


def read(label):
    k, p = first_actions(label)
    w = weights(p)
    assert np.max(abs(w @ k - [0, 1, 0, 1])) < 2e-14
    return {
        "label": label,
        "charge": f.law.Q[label],
        "first_E_escape": p,
        "unequal_EA_AB_BD_AC": k.tolist(),
        "constant_AB_BD_AC_to_inside": w.tolist(),
        "BD_to_AC": float(w[2] / w[3]),
        "gain_BD_AC_to_inside": float(sum(w[2:])),
    }


def report():
    f.registration()
    f.primary()
    return {
        "manifest": f.archive.stream.PIN,
        "columns": "ABCD",
        "strict": read(5),
        "prepared": read(1),
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
