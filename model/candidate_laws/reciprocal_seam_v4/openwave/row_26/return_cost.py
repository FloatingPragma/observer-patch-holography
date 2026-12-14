"""What complete blank returns alone imply for positive accumulated action."""

from hashlib import sha256
import json
from math import log, pi, sqrt
from pathlib import Path

import numpy as np

from . import blank_gain, outer_mass as om

OUT = Path(__file__).with_suffix(".json")
UNIT = om.UNIT
WORDS = np.indices((3,) * 5).reshape(5, -1).T


def record(g):
    """Every launch word has equal prior. Match masks in path order, 1 = match."""
    prob = np.abs(g) ** 2 / len(WORDS)
    match = (WORDS[:, None] == WORDS[None, :]).astype(int)
    mask = match @ (2 ** np.arange(4, -1, -1))
    full = np.bincount(mask.ravel(), weights=prob.ravel(), minlength=32)
    return dict(
        matches=om.s.pack(full),
        each=om.s.pack(np.einsum("ij,ijk->k", prob, match)),
        complete=om.s.pack(full[-1]),
    )


def limit(p):
    share = blank_gain.LOW / (2 * blank_gain.D)
    cost = share * (1 - sqrt(p))
    cap = log(2) / (40 * pi)
    return dict(
        action_floor=om.s.pack(cost),
        length_ceiling=om.s.pack(cap / cost) if cost else None,
        multiplier_at_three_quarters=om.s.pack(0.75 * cost / cap),
    )


def grouped(g):
    k = (np.diff(WORDS) != 0).sum(1)
    count = np.bincount(k)
    same = np.bincount(k, weights=abs(g.diagonal()) ** 2) / count
    # Average amplitude bound BEFORE pooling the five return probabilities.
    upper = count @ np.sqrt(same) / len(WORDS)
    return dict(count=count.tolist(), repeats=om.s.pack(same), **limit(upper**2))


def read():
    ref, _, (a, b), _ = om.t.j.prepare()
    psi, _ = om.s.st.launch()
    w = (ref + psi) / 2
    base = np.eye(243)
    runs = dict(idle=base, A=a, BA=b @ a, undo=a.conj().T @ a)
    # Read each active odd rate on independent, unmarked copies.
    odds = []
    for j, g in enumerate((a, b)):
        for i in (j, j + 2):
            idx = np.arange(243).reshape((3,) * 5).swapaxes(i, i + 1).ravel()
            odds.append(np.trace(w - w[idx]).real / 2)
        w = g @ w @ g.conj().T
    mass = json.loads(om.OUT.read_bytes())
    return dict(
        chart=mass["chart"],
        outer_sha256=sha256(om.OUT.read_bytes()).hexdigest(),
        reference_sha256=sha256(om.t.j.WITNESS.read_bytes()).hexdigest(),
        unit=UNIT,
        blank={name: record(g) for name, g in runs.items()},
        blind_odds_1324=om.s.pack(odds),
        blind_contact_action=om.s.pack(sum(odds) * pi / 2),
        share=[blank_gain.LOW, 2 * blank_gain.D],
        cap=om.s.pack(log(2) / (40 * pi)),
        two_counts=limit(float(np.mean(abs(runs["BA"].diagonal()) ** 2))),
        with_return_error_001=limit(16 / 81 + 0.001),
        endpoint_only=limit(2 / 3),
        initial_groups=grouped(runs["BA"]),
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
