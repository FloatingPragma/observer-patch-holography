"""Compare the six- and five-holder releases by terminal colour records."""

import json
from pathlib import Path

import numpy as np

from . import one_visit, six_radii as s

OUT = Path(__file__).with_suffix(".json")
SIGNS = np.array([1, -1, -1, 1, 1, -1])
WORDS = np.indices((3,) * 6).reshape(6, -1)
SAME = (np.diff(WORDS, axis=0) == 0).astype(float)
A, B, HELD = (1, 3), (0, 2, 4), (2, 4)
UNIT = 192


def launches():
    for name, z in one_visit.tables():
        yield name, z
        if name == "three":
            uniform = np.zeros(729)
            uniform[0] = 1
            yield (
                "diluted_three",
                np.column_stack((z, np.sqrt(2) * uniform)) / np.sqrt(3),
            )


def turn(z, order):
    for j in order:
        z = (z + 1j * z[s.SWAP[j]]) / (1 + 1j)
    return z


def terminal(z):
    """One random common basis. Columns are incoherently pooled trials."""
    prob = np.zeros(729)
    for basis in one_visit.bases():
        y = z.reshape((3,) * 6 + (-1,))
        for j in range(6):
            y = np.moveaxis(np.tensordot(basis.conj().T, y, axes=(1, j)), 0, j)
        prob += np.sum(abs(y.reshape(729, -1)) ** 2, axis=1) / 4
    assert abs(prob.sum() - 1) < 2e-14
    return prob


def signed(prob):
    counts = sum((SIGNS @ (WORDS == c)) ** 2 for c in range(3))
    return counts @ prob


def score(z):
    """Full-guide A-origin score on fresh copies stopped at 0, 1, 3."""
    x, y, w = (1 - 2 * SAME @ terminal(turn(z, seq)) for seq in ((), A, A + B + A))
    return (
        2 * (x[0] + x[4] + w[0] + w[4])
        + x[1]
        + x[3]
        + y[0]
        + y[4]
        + 2 * y[2]
        + w[1]
        + w[3]
    )


def trial(z):
    live, held = turn(z, A + B), turn(z, A + HELD)
    f, g = terminal(live), terminal(held)
    r, h, reverse = signed(f), signed(g), signed(g[s.SWAP[0]])
    p = 1 - 2 * SAME @ f
    q = score(live)
    readings = dict(
        live_odds=p,
        signed=[r, h, reverse],
        inferred_pressure=(3 * (h + reverse) / 2 - r - 6) / 6,
        central_match_count_three=SAME[2] @ terminal(turn(held, A)),
        live_score=q,
        restored_change=[score(held) - q, score(turn(held, A + HELD)) - q],
    )
    packed = {}
    for k, v in readings.items():
        x = UNIT * np.asarray(v)
        assert np.max(abs(x - np.rint(x))) < 1e-9
        packed[k] = np.rint(x).astype(int).tolist()
    return packed


def read():
    return dict(
        chart=s.chart(),
        units_per_one=UNIT,
        signs=SIGNS.tolist(),
        held_sweeps=[1, 2],
        trials={name: trial(z) for name, z in launches()},
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
