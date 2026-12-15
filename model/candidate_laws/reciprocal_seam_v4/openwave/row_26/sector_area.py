"""A fixed two-sector code with equal volume labels and different edge entropies."""

import json
from math import log, sqrt
from pathlib import Path

import numpy as np

OUT = Path(__file__).with_suffix(".json")
STOPS = (-1 / 8, 0, 1 / 8)


def encoding():
    """Input (flag, field). A sees (flag, field, edge), B sees (flag, edge)."""
    v = np.zeros((2, 2, 2, 2, 2, 2, 2))
    for f in range(2):
        v[0, f, 0, 0, 0, 0, f] = 1
        for e in range(2):
            v[1, f, e, 1, e, 1, f] = 1 / sqrt(2)
    return v.reshape(32, 4)


def margins(rho):
    v = encoding()
    joint = (v @ rho @ v.conj().T).reshape(8, 4, 8, 4)
    return joint.trace(axis1=1, axis2=3), joint.trace(axis1=0, axis2=2)


def entropy(rho):
    p = np.linalg.eigvalsh(rho)
    p = p[p > 0]
    return float(-p @ np.log(p))


def launch(c, t):
    flag = np.diag([0.5 + c * t, 0.5 - c * t])
    field = np.diag([0.75 - t, 0.25 + t])
    return np.kron(flag, field)


def read(c, t):
    a, b = margins(launch(c, t))
    frequencies = a.diagonal().reshape(2, 2, 2)
    hot = b.diagonal().reshape(2, 2)
    return {
        "t": t,
        "field_one_A": round(float(frequencies[:, 1].sum()), 12),
        "flag_one_B": round(float(hot[1].sum()), 12),
        "edge_one_A": round(float(frequencies[:, :, 1].sum()), 12),
        "edge_one_B": round(float(hot[:, 1].sum()), 12),
        "entropy_A": round(entropy(a), 12),
        "entropy_B": round(entropy(b), 12),
    }


def report():
    return {
        "domain": "Supplied finite code, equal volume labels, entropy in nats",
        "controls": [
            {
                "c": c,
                "edge_entropy_slope": round(-c * log(2), 12) if c else 0,
                "entropy_A_slope": round(log(3) - c * log(2), 12),
                "readings": [read(c, t) for t in STOPS],
            }
            for c in (0, 1, 2)
        ],
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
