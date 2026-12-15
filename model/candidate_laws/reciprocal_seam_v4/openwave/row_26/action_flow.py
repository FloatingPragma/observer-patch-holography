"""Three local colour reports predict a contact response and a held match."""

import json
from pathlib import Path

import numpy as np

from . import colour_ruler as c

OUT = Path(__file__).with_suffix(".json")
UNIT = np.eye(27)
DG = np.kron(c.SWAP, c.ONE)
GH = np.kron(c.ONE, c.SWAP)
DH = DG @ GH @ DG
ODD = (UNIT - GH) / 2
LABELS = np.array([1, -1, 0])
SCORE = np.kron(np.kron(LABELS, LABELS), LABELS)


def axes():
    """Columns are +, -, unused in each local setting."""
    x = np.array([[1, 1, 0], [1, -1, 0], [0, 0, np.sqrt(2)]]) / np.sqrt(2)
    y = np.diag([1, 1j, 1]) @ x
    return np.kron(np.kron(x, y), c.ONE)


def pass_dg(p, visibility, sender=c.MIXED):
    """+1 is native. Other settings are comparison channels only."""
    if not -1 <= visibility <= 1:
        raise ValueError("Visibility must be in [-1, 1]")
    initial = np.kron(sender, c.invariant(p))
    phase = 1j * (DG @ initial - initial @ DG)
    return (initial + DG @ initial @ DG + visibility * phase) / 2


def pass_gh(first):
    turn = (UNIT + 1j * GH) / (1 + 1j)
    return turn @ first @ turn.conj().T


def mean(effect, trial):
    return float(np.einsum("ij,ji->", effect, trial).real)


def trial(p, visibility):
    first = pass_dg(p, visibility)
    second = pass_gh(first)
    hist = np.diag(axes().conj().T @ first @ axes()).real
    triple = float(hist @ SCORE)
    weight = float(hist @ SCORE**2)
    # Average the match on the three coordinate launches before forgetting D.
    matches = []
    for ray in c.ONE:
        label = np.outer(ray, ray)
        dest = pass_gh(pass_dg(p, visibility, label))
        matches.append(mean(np.kron(np.eye(9), label), dest))
    return dict(
        visibility=visibility,
        xyz=hist.tolist(),
        sign=triple,
        nonzero=weight,
        entropy=float(-hist @ np.log(hist)),
        gh_odd_at_one=mean(ODD, first),
        dh_odd_at_one=mean((UNIT - DH) / 2, first),
        predicted_odd_derivative=3 * triple,
        dh_odd_at_two=mean((UNIT - DH) / 2, second),
        dg_odd_at_two=mean((UNIT - DG) / 2, second),
        dh_minus_dg_at_two=mean((DG - DH) / 2, second),
        max_abs_pair_split=abs(1 / 3 - p),
        predicted_match=0.5 - 1.5 * triple,
        measured_match=float(np.mean(matches)),
    )


def report():
    return dict(
        scope="Calculated follow-up. Native DG and GH for visibility 1. Only DG changes in controls.",
        manifest_sha256=c.reg.DIGEST,
        stations={h: c.IDS[c.HOMES.index(h)] for h in "DGH"},
        ports_at_g=c.ports(),
        label_order="D, G, H (H fastest). Each has outcomes +1, -1, 0.",
        records={
            label: [trial(p, v) for v in (1, 0, -1)]
            for label, p in [("1/6", 1 / 6), ("1/3", 1 / 3), ("1/2", 1 / 2)]
        },
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
