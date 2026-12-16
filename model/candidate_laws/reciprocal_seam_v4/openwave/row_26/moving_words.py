"""One older pair of signs, then a supplied joint exterior comparison."""

from itertools import product
import json
from math import log

import numpy as np

from . import moving_ceiling as m

n = m.n
WORDS = tuple(product((0, 1), repeat=2))


def old(a, b):
    return (n.P[0] if a else n.ID - n.P[0]) @ (n.P[4] if b else n.ID - n.P[4])


def dark(i, j, k, other, letter):
    """Odd on ij while k and other both report letter. Zero-based indices."""
    effect = np.zeros_like(n.ID)
    for h, w in enumerate(n.WORDS):
        if w[k] == w[other] == letter and w[i] == 0 and w[j] == 4:
            v = list(w)
            v[i], v[j] = 4, 0
            row = n.ID[h] - n.ID[n.WORDS.index(tuple(v))]
            effect += np.outer(row, row) / 2
    return effect


def effects():
    hits = [dark(*sites, d) for sites in ((0, 5, 1, 4), (1, 4, 0, 5)) for d in (0, 4)]
    return np.array([*hits, n.ID - sum(hits)])


def joint(x):
    """Numerators out of 320 for input x = 20 rho."""
    rows = []
    for word in WORDS:
        k = n.B @ n.A @ old(*word) @ n.B
        q = 16 * np.einsum("aij,ji->a", effects(), k @ x @ k.conj().T)
        assert np.array_equal(q, np.rint(q.real))
        rows.append(q.real.astype(int).tolist())
    return rows


def report():
    return {
        "source": "moving_ceiling.json",
        "manifest": m.report()["manifest"],
        "old_odd12_odd56": ["00", "01", "10", "11"],
        "later": [
            "16 odd,25=00",
            "16 odd,25=44",
            "25 odd,16=00",
            "25 odd,16=44",
            "rest",
        ],
        "denominator": 320,
        "moving": joint(m.table(1, 1, -1)),
        "uniform": joint(n.ID),
        "support_log_gain_nats": log(5) / 10,
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
