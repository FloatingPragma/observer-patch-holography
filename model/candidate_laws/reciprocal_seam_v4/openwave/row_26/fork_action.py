"""Use the four original fork rates with the vacant spare and predict neutral signs."""

import json
from pathlib import Path

import numpy as np

from ..row_27 import fork_current as fork

OUT = Path(__file__).with_suffix(".json")
N = fork.stress.nb
CODE = N.ID[:, [N.WORDS.index(w) for w in fork.WORDS]]
CURRENT_ODD = np.array([[1, 0, 1, 0], [0, 1, 0, 1]])


def signs():
    # P before the first visit. A, B and C immediately before the
    # corresponding *active* contacts, without any intermediate read.
    p = N.P[2]
    a = N.pull(N.B, p)
    b = N.pull(N.F, N.P[1])
    c = N.pull(N.F, N.P[3])
    # Four-outcome instrument. Keep both first results.
    even = N.ID - p
    z = fork.stress.letter(3)
    joint = [p @ a @ p, p @ (N.ID - a) @ p, even @ z @ even, even @ (N.ID - z) @ even]
    return N.pull(CODE, np.stack([p, a, b, c, *joint]))


def panel():
    e = fork.effects(0)
    return np.vstack([e[k][::-1] for k in fork.SITES])


def calibration(e):
    # The two orientations are prepared on distinct copies.
    rates = np.array(
        [[fork.rates(e, i, i + 1, phase) for phase in (1j, -1j, -1, 1)] for i in (0, 2)]
    )
    return rates, np.column_stack(
        [
            v
            for plus, minus, odd, even in rates
            for v in ((plus - minus) / 2, odd - even)
        ]
    )


def report():
    rates, matrix = calibration(panel())
    inverse = np.linalg.inv(matrix)
    decode = CURRENT_ODD @ inverse
    # One matched pair. Launch native current signs in one orientation,
    # sharp odd vs even in its complement, choosing orientation fairly.
    diffs = (rates[0, 0] - rates[0, 1] + rates[1, 2] - rates[1, 3]) / 2
    j, p = decode @ diffs
    return dict(
        manifest=json.loads(fork.guide.guide.OUT.read_text())["manifest"],
        columns=["1 on", "1 off", "Y on", "Y off"],
        calibration_order=["plus", "minus", "odd", "even"],
        by_orientation=rates.tolist(),
        response=matrix.tolist(),
        inverse_row_norm=float(np.linalg.norm(inverse, np.inf)),
        current_odd=decode.tolist(),
        held=dict(
            raw_change=diffs.tolist(),
            Q_J=[2 * p, j],
            active_odd_changes=[p / 2, -j / 8, j / 8],
        ),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
