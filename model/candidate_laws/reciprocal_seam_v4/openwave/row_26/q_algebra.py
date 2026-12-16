"""Which central question survives the two choices of material stop at Q?"""

import json
from fractions import Fraction as F
from pathlib import Path

import numpy as np

from . import q_release as qr

OUT = Path(__file__).with_suffix(".json")
WORDS = (*qr.NAMES, "AB", "CD")
EYE = np.eye(6)
MINUS = (EYE[0] - EYE[3]) / np.sqrt(2)
PLUS = (EYE[1] + EYE[2]) / np.sqrt(2)
DOMAINS = {"launch": np.stack([MINUS, PLUS], axis=1), "four": EYE[:, :4], "six": EYE}


def experiment():
    p, h, panel, _ = qr.apparatus()
    names = [
        "".join(k for k in "ABCD" if word[panel.owners.index(h[k])] == 5)
        for word in panel.words
    ]
    ids = [names.index(w) for w in WORDS]
    period = np.column_stack([panel.evolve(2, EYE[i])[ids] for i in ids])
    q = tuple(p.reg["panels"]["Q"]["tap"])
    letters = []
    for i in ids:
        state = (qr.sharp(h, panel, i, False), [F()] * len(p.chart.area))
        row = []
        for _ in range(2):
            state = qr.fb.step(p.chart, state)
            x = 81 * state[0][q]
            assert x.denominator == 1
            row.append(int(x))
        letters.append(row)
    return p.faces["runs"]["level202-r3000"], period, np.array(letters)


def effects(basis, letters):
    """Effects on the input space of an isometry into the six closure words."""
    return {
        int(y): basis[letters == y].conj().T @ basis[letters == y]
        for y in np.unique(letters)
    }


def commuting_size(family):
    """Dimension of the simultaneous commutant. The note gives the exact proof."""
    eye = np.eye(len(family[0]))
    stack = np.vstack([np.kron(eye, a) - np.kron(a.T, eye) for a in family])
    return int(stack.shape[1] - np.linalg.matrix_rank(stack, tol=1e-9))


def comparison(step, letters, basis):
    early = effects(basis, letters[:, 0])
    late = effects(step @ basis, letters[:, 0])
    extra = effects(step @ basis, letters[:, 1])[2]
    common = early[0]
    common = common - 2 * common @ late[18] @ common
    family = [*early.values(), *late.values()]
    return {
        "commutant_Q1": commuting_size(family),
        "commutant_with_one_Q2_question": commuting_size([*family, extra]),
        "commutator_norm": float(np.linalg.norm(common @ extra - extra @ common, 2)),
        "smallest_off_diagonal": float(
            np.min(abs(extra[np.triu_indices(len(extra), 1)]))
        ),
    }


def report():
    manifest, step, letters = experiment()
    early = step[:, [0, 3]]
    late = step @ early
    return {
        "manifest": manifest,
        "letters_times_81": dict(zip(WORDS, letters.tolist(), strict=True)),
        "domains": {k: comparison(step, letters, b) for k, b in DOMAINS.items()},
        "launch_before_first_visit": {
            name: {
                "material_2": (abs(early[:, i]) ** 2).tolist(),
                "material_4": (abs(late[:, i]) ** 2).tolist(),
            }
            for i, name in enumerate(("AD", "BC"))
        },
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
