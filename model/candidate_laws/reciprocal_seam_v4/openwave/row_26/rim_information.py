"""One visit from outside to inside, with a separate comparison at the two ends."""

from itertools import combinations
import json
from pathlib import Path

import numpy as np

from ..row_27 import collision_phase as collision
from . import joint_regions as jr

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**10
TRIPLE = (1, 2, 3)
EDGES = list(combinations(range(6), 2))
BET = 2 * np.log(2) / 3
GAP = np.log(28 / 17)
RAW = 2 * BET / np.log(56 / 45)
SWAP = jr.swaps(6)
RANKS = np.array([10, 8, 8, 1])


def transform(q, i, j, angle):
    perm = SWAP[i, j]
    a, b = np.cos(angle), 1j * np.sin(angle)
    ket = a * q + b * q[perm]
    return a * ket + b.conjugate() * ket[:, perm]


def release(amount, angle=np.pi / 4):
    eye = np.eye(729)
    # The exterior perturbation can be prepared as a mixture, see the note.
    initial = jr.prepare(6) + amount * (eye - 3 * eye[SWAP[2, 4]]) / 729
    launch = transform(initial, 1, 2, angle)
    after = transform(transform(launch, 1, 2, angle), 3, 4, angle)
    return launch, after


def kl(x, y):
    f = np.asarray(x)
    g = np.asarray(y)
    ok = f > 0
    return np.sum(f[ok] * np.log(f[ok] / g[ok]))


def gap(x, y):
    return kl([x, 1 - x], [y, 1 - y])


def entropy(p):
    return -kl(p, np.ones_like(p))


def projectors():
    c = jr.sector(3)
    eye = np.eye(27)
    p = (eye - eye[jr.swaps(3)[0, 2]]) / 2
    return (c[0][1], c[1][1] @ (eye - p), c[1][1] @ p, c[2][1])


def rates(q):
    # Equal replies for each pair in four randomly shared bases, read on fresh
    # copies. These are raw outcomes, not the probabilities of the sign.
    return np.array(
        [np.vdot(collision.pointer.BASIS_EFFECT, jr.marginal(q, e)).real for e in EDGES]
    )


def pack(x):
    return np.rint(UNIT * np.asarray(x)).astype(int).tolist()


def record(q):
    t = jr.marginal(q, TRIPLE)
    agreement = rates(q)
    sectors = np.array([np.vdot(op, t).real for op in projectors()])
    p = 1 - 2 * agreement[EDGES.index((1, 3))]
    h = entropy(np.repeat(sectors / RANKS, RANKS))
    # Block-uniformity is verified separately in the test. H is the
    # entropy of that list, not just the entropy of four aggregate bins.
    j = gap(p, 1 / 3)
    i = gap((1 - p) / 2, 1 / 3)
    return dict(
        match=pack(agreement),
        class_probability=pack(sectors),
        H_J_I=pack([h, j, i]),
        at_B=collision.pressure(q)["B"],
    )


def report():
    def pair(amount, angle=np.pi / 4):
        return [record(q) for q in release(amount, angle)]

    return dict(
        chart=json.loads(jr.OUT.read_bytes())["chart"],
        scale=UNIT,
        pairs=[list(e) for e in EDGES],
        classes=["symmetric", "mixed even", "mixed odd", "alternating"],
        at_B_columns=["match", "other_turned", "own_turned", "incoming", "pressure"],
        reference=pair(0)[0],
        plus=pair(1 / 12),
        minus=pair(-1 / 12),
        double=pair(1 / 12, np.pi / 2),
        idle=pair(1 / 12, 0),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
