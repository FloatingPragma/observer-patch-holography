"""A read-and-forget bit at X and terminal charge questions at 1 and Y."""

import json
from pathlib import Path

import numpy as np

from ..row_23 import neutral_stress as stress
from ..row_26 import probe_guide as guide

OUT = Path(__file__).with_suffix(".json")
ORDER = "123456XY"
WORDS = (stress.U, stress.V, *[tuple(4 - i for i in w) for w in (stress.U, stress.V)])
STOPS = {3: "1", 4: "XY", 6: "1", 7: "Y", 9: "1", 10: "Y"}
SITES = ("1@6", "Y@7")


def experiment(spare):
    sheet = guide.registration()["1235"]
    s, _, initial, loc = guide.open_guide(sheet, [3, 2], [1, spare])
    return s, initial[:, [guide.WORDS.index(w) for w in WORDS]], loc


def effects(spare):
    s, launch, loc = experiment(spare)
    gates = guide.gates(s)
    first = guide.advance(gates[0], launch)
    hit = (loc[:, ORDER.index("X")] == 1)[:, None]
    x = np.column_stack([first * hit, first * ~hit])
    out = {}
    for k in range(1, max(STOPS)):
        x = guide.advance(gates[k % 3], x)
        for name in STOPS.get(k + 1, ""):
            a, b = np.hsplit(x[loc[:, ORDER.index(name)] == 1], 2)
            on = a.conj().T @ a + b.conj().T @ b
            off = (a + b).conj().T @ (a + b)
            out[f"{name}@{k + 1}"] = np.stack([off, on])
    return out


def row(e):
    d = e[1] - e[0]
    return np.array([-d[0, 1].imag, -2 * d[0, 1].real])


def rates(e, i, j, phase):
    x = (np.eye(4)[i] + phase * np.eye(4)[j]) / np.sqrt(2)
    return (x.conj() @ e @ x).real


def report():
    fixed, filled = effects(0), effects(4)
    fair = {key: (v + filled[key]) / 2 for key, v in fixed.items()}
    matrix = np.stack([row(fair[key]) for key in SITES])
    inv = np.linalg.inv(matrix)

    def responses(key):
        e = fair[key]
        d = fixed[key][1] - fixed[key][0]
        return dict(
            plus=rates(e, 0, 1, 1j).tolist(),
            minus=rates(e, 0, 1, -1j).tolist(),
            odd=rates(e, 0, 1, -1).tolist(),
            even=rates(e, 0, 1, 1).tolist(),
            fixed_spare_memory=float(-d[0, 1].imag + d[2, 3].imag),
            hidden_joint=float(2 * (e[1, 0, 2] - e[0, 0, 2]).real),
        )

    return dict(
        manifest=json.loads(guide.guide.OUT.read_text())["manifest"],
        scope="Calculated charge questions, X on minus off, fair independent Y unless fixed.",
        rate_order=["off", "on"],
        responses={key: responses(key) for key in fair},
        leaves=list(SITES),
        current_odd_matrix=matrix.tolist(),
        inverse=inv.tolist(),
        held_home=(row(fair["X@4"]) @ inv).tolist(),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
