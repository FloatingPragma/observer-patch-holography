"""Two logged exchanges and the unprobed colour score between them."""

from fractions import Fraction as F
import json
from pathlib import Path
import numpy as np

from ..row_26 import six_radii as s, stress_balance

OUT = Path(__file__).with_suffix(".json")
STEP = F(1, 128)
GAP = 2**20
PAIR = np.eye(9)
SWAP = PAIR[np.arange(9).reshape(3, 3).T.ravel()]
TURN = (PAIR + 1j * SWAP) / (1 + 1j)


def appointments():
    # Rows are the issued pair, columns the two logged outcomes.
    weights = np.rint(2 * abs(TURN.T) ** 2).astype(int)
    sent = np.arange(9)
    confirmed = sent // 3 != sent % 3
    selected = weights[confirmed].copy()
    selected[:, ~confirmed] = 0
    selected *= 1 - np.eye(9, dtype=int)[confirmed]
    assert selected.sum() == 6
    assert np.array_equal(selected.sum(axis=0).reshape(3, 3), 1 - np.eye(3))
    return weights.tolist(), F(int(selected.sum()), 18)


def propagate(memory):
    # Write the central derivative as -(XY*+YX*)/(6d). For stored colours
    # use the three mirrored pairs. Otherwise trace out four old colours
    # and insert four independent blanks, one column per assignment.
    eye = np.eye(729, dtype=complex)
    if memory:
        ids = 3 ** np.arange(5, -1, -1)
        x, y = eye[:, ids[:3]], eye[:, ids[:2:-1]]
        d = 1
    else:
        x, y = [eye[:, s.GRID[:, :, a, b, :, :].ravel()] for a, b in [(0, 1), (1, 0)]]
        d = 81

    def turn(z, k):
        return ((1 - 1j) * z + (1 + 1j) * z[s.SWAP[k]]) / 2

    def odd(v, w, k):
        # Orthogonal columns kill the identity term of (I-S)/2.
        return F(float(np.vdot(w, v[s.SWAP[k]]).real)) / (6 * d)

    rows = []
    for stop in range(6):
        h = 1 - stop % 2
        p = [odd(x, y, k) for k in range(5)]
        q = [2 * p[0]]
        for j in range(1, 5):
            active = j - (j - h) % 2
            idle = 2 * j - 1 - active
            q.append(p[active] + 2 * odd(turn(x, active), turn(y, active), idle))
        q.append(2 * p[4])
        assert sum(q) == F(1, 3)
        _, flux, force, _ = stress_balance.step(np.array(q), np.array(p), h)
        pressure = (force[:-1] + force[1:]) / 2
        rows.append((np.array(p), np.array(q), pressure, flux))
        for k in range(h, 5, 2):
            x, y = turn(x, k), turn(y, k)
    return rows


def short_checks(memory):
    rows = propagate(memory)
    out = []
    for k in (0, 1):
        first, second = rows[2 * k : 2 * k + 2]
        assert np.array_equal(second[1] - first[1], -np.diff(first[3]))
        stops = [rows[2 * k + j][0] for j in (0, 1, 3)]
        x, y, z = stops
        total = (
            2 * (x[0] + x[4])
            + x[1]
            + x[3]
            + y[0]
            + y[4]
            + 2 * y[2]
            + z[1]
            + z[3]
            + 2 * (z[0] + z[4])
        )
        assert total == sum(first[1])
        matches = [[str(F(1, 3) - STEP * p / 2) for p in pp] for pp in stops]
        out.append(
            dict(
                sweeps=k,
                match_at_step=matches,
                site_slopes=list(map(str, first[1])),
                pressure_slopes=list(map(str, (first[2] + second[2]) / 2)),
                Q_slope=str(total),
            )
        )
    return out


def read():
    counts, p = appointments()
    return dict(
        chart=s.chart(),
        step=str(STEP),
        outcome_twice_probability=counts,
        single_success=str(p),
        both_windows_both_links=str(p**4),
        stops=[0, 1, 3],
        reset=short_checks(False),
        memory=short_checks(True),
        by_conservation=dict(
            sweeps_to_A=GAP - 2,
            second_B_count=2 * GAP,
            Q_reference="16/3",
            Q_at_step=str(F(16, 3) + STEP / 3),
            max_adjacent_ratio=str(F(GAP + 1, GAP - 1)),
        ),
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
