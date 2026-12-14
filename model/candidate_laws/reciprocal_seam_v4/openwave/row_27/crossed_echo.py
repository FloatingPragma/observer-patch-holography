"""Local return records at opposite ends on the stationary five-holder guide."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import relay_phase as r

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**10
HIT = r.first.DIGITS == 0
TAG = np.diag([1, 0, 0])


def visit(x, n, mark=None):
    """Both simultaneous turns. Retain both answers at the optional local test."""
    if mark is not None:
        h = HIT[mark]
        x = x * (h[:, None] == h)
    for edge in (n % 2, n % 2 + 2):
        s = r.first.pair.SWAP[edge]
        x = x + 1j * x[s]
        x = (x - 1j * x[:, s]) / 2
    return x


def inputs():
    _, arms = r.first.inputs()
    # Same 12 chart rotations on the monochrome word. The 3 cyclic shifts
    # give three basis vectors. The 9 Fourier choices give equal amplitudes.
    blank = np.ones((243, 243)) / 243
    u = 9 * blank
    for j in (0, 121, 242):
        u[j, j] += 1
    return dict(
        R=arms["reference"],
        psi=arms["psi"],
        conjugate=arms["conjugate"],
        W=(arms["reference"] + arms["psi"]) / 2,
        U=u / 12,
    )


def probe(rho, side, d, early_marks=False, always=False, extra=0):
    """Rows are emitted blank/tag. Columns include both reply settings."""
    assert extra >= 0 and extra % 2 == 0
    start = 4 * side
    step = 1 - 2 * side
    far = start + d * step
    if side:
        rho = visit(rho, 0)
    direct = np.zeros(2)
    back = np.zeros((2, 2))
    for i, symbol in enumerate([r.MIXED, TAG]):
        x = r.replace(rho, start, symbol)
        for k in range(d):
            x = visit(x, side + k, start + step * k if early_marks else None)
        branches = []
        for flag in [False, True]:
            take = HIT[far] == flag
            branch = x * take[:, None] * take
            for k in range(1 + extra):
                branch = visit(branch, side + d + k)
            branches.append(branch)
        direct[i] = branches[1].trace().real
        for mode in (0, 1):
            trial = sum(
                r.replace(x, far, TAG if mode and (flag or always) else r.MIXED)
                for flag, x in enumerate(branches)
            )
            for k in range(d):
                trial = visit(trial, side + d + 1 + extra + k, far - step * k)
            back[i, mode] = trial.diagonal()[HIT[start]].real.sum()
    return np.column_stack((direct, back))


def read():
    src = json.loads(r.first.OUT.read_bytes())
    trials = inputs()
    rows = {}
    for label, rho in trials.items():
        record = np.array([[probe(rho, j, d) for d in range(1, 5)] for j in (0, 1)])
        rows[label] = np.rint(UNIT * record).astype(int).tolist()
    return dict(
        chart=src["chart"],
        first_answer_sha256=sha256(r.first.OUT.read_bytes()).hexdigest(),
        unit=UNIT,
        launch_ages=[0, 1],
        senders=[291, 480],
        first=[1, 2, 3, 4],
        stop=[3, 5, 7, 9],
        arms=["blank", "tag"],
        columns=["relay_hit", "return_off", "return_on"],
        trials=rows,
        calibrated_length_per_count=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
