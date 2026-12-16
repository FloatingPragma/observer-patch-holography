"""Three exchange frequencies for a moving source with two fixed exterior panels."""

import json
from math import log

import numpy as np

from ..row_23 import neutral_balance as n
from .crossing_bit import INPUTS


def cross(i, j):
    x, y = (n.ID + n.ID[::-1])[[i, j]]
    return np.outer(x, y) + np.outer(y, x)


def table(t, a, b):
    """Twenty times the normalized preparation in neutral word order."""
    return n.ID + t * n.ID[::-1] + a * cross(3, 6) + b * cross(8, 9)


def predict(t, a, b):
    spectrum = [1 - t] * 10 + [1 + t] * 6 + [1 + t + 2 * x for x in (a, -a, b, -b)]
    assert min(spectrum) >= 0
    return sum(w * log(w) / 20 for w in spectrum if w)


def score(effect, x):
    return float(np.trace(effect @ x).real) / 20


def read(x):
    plus = (n.ID + n.swap(0) @ n.swap(2) @ n.swap(4)) / 2
    y = n.B @ x @ n.B.conj().T
    z = n.B @ n.F @ x @ n.F.conj().T @ n.B.conj().T
    return {
        "odd23_0": score(n.P[1], x),
        "odd45_0": score(n.P[3], x),
        "product_plus_1": score(plus, y),
        "odd12_3": score(n.P[0], z),
        "odd56_3": score(n.P[4], z),
        "ordered_exchange": score(n.Q, x),
    }


def report():
    data = json.loads(INPUTS.read_text())
    return {
        "manifest": data["manifest"],
        "entries": [s["entry"] for s in data["sources"]],
        "uniform": read(n.ID),
        "moving": read(table(1, 1, -1)),
        "entropy_drop_nats": predict(1, 1, -1),
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
