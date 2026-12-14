"""Two independent tags on one continuing five, with a delay-independent floor."""

from fractions import Fraction as F
import json
from pathlib import Path

import numpy as np

from . import live_echo as m, shared_relays

D = 2**29
OUT = Path(__file__).with_suffix(".json")
UNIT = 10**9


def lift(k, x, rest):
    ids = np.argsort(m.ROWS[k].ravel())
    return np.kron(x, rest)[np.ix_(ids, ids)]


def record(i, j, rho, flight):
    """Two unnormalized first outcomes, averaged only after tagging and reading."""
    pair = sum(rho[np.ix_(q, q)] for q in m.ROWS[i])
    hit, miss, omit = np.zeros((3, 243, 243), complex)
    for x in m.v.settings():
        y = flight @ lift(i, x, pair) @ flight.conj().T / 12
        p = lift(j, x, m.EYE)
        h = p @ y @ p
        hit += h
        miss += y - p @ y - y @ p + h
        omit += y
    return hit, miss, omit


def experiment(i, j, states, a, b, power):
    lag = 2 + (i - (i > j)) % 2
    seq = [0, 1, 0][:lag]
    for k in range(lag):
        assert not m.tag(i, j, m.EYE, seq[:k]).any()
    mat = m.tag(i, j, m.EYE, seq)
    assert np.array_equal(mat, mat.conj().T)
    if lag == 2:
        assert not ((mat - 48 * m.EYE) @ (mat - 192 * m.EYE)).any()
    E = lift(i, np.eye(3), mat) / (36 * 4**lag)
    mean = np.trace(E).real / 243
    variance = np.vdot(E, E).real - 243 * mean**2
    T = b @ a if lag == 2 else a @ b @ a
    R = power @ T.conj().T
    future = R.conj().T @ E @ R
    trials = []
    for state in states[:2]:
        hit, miss, omit = record(i, j, state, T)
        first = np.trace(hit).real
        assert abs(first - 1 / 3 - np.vdot(E, state).real) < 1e-12
        p = np.vdot(hit + miss, hit + miss).real
        assert first > 1 / 3 + 0.083 and p < 0.00481
        if lag == 3:
            assert mean - np.sqrt(variance * (p - 1 / 243)) > 0.040

        def match(y):
            return np.trace(y).real / 3 + np.vdot(future, y).real

        rates = np.array([first, match(hit), match(miss), match(omit)])
        assert rates[1] + rates[2] > 1 / 3 + 0.040
        trials.append(
            dict(
                purity=round(UNIT * p), rates=np.rint(UNIT * rates).astype(int).tolist()
            )
        )
    return dict(
        sender=i,
        receiver=j,
        receipts=[lag, D + lag],
        trace=int(mat.trace().real),
        square=int(np.vdot(mat, mat).real),
        trials=trials,
    )


def read():
    chart = json.loads(shared_relays.OUT.read_bytes())
    states, (a, b) = m.refs.model()
    power = np.linalg.matrix_power(b @ a, D // 2)
    assert np.linalg.norm(power.conj().T @ power - np.eye(243)) < 2e-6
    return dict(
        inputs={p.name: m.source.digest(p) for p in (shared_relays.OUT, m.refs.OUT)},
        paths=[r["holders"] for r in chart["charts"]],
        sends=[0, D],
        preparations=["reference", "uniform"],
        unit=UNIT,
        rate_order=[
            "first",
            "hit_and_second",
            "miss_and_second",
            "second_if_omit_first_read",
        ],
        trials=[experiment(i, j, states, a, b, power) for i, j in m.PAIRS],
        eight_count_excess=float(F(18, D - 9)),
        measured_lapse=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2, allow_nan=False))
