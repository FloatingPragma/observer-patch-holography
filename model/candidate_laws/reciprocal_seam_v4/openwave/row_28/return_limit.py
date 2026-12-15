"""First-return monitoring followed by one terminal comparison."""

import json
from pathlib import Path

import numpy as np

from ..row_26 import neutral_collision as signs, return_frame as rf

r = rf.h.r
OUT = Path(__file__).with_suffix(".json")
PILOTS = np.stack([r.PAULI[0], *(r.PAULI[0] + r.PAULI[1:])]) / 2
HORIZONS = (8, 32, 256)


def histories(u, lower, v):
    first = u @ v
    outcomes = rf.labels(lower, "local")
    return [
        v.T @ first,
        *[v.T @ u @ ((outcomes == code)[:, None] * first) for code in (4, 7)],
    ]


def readout(x):
    mass = np.trace(x).real
    return np.r_[mass, mass * signs.single(x / mass)]


def channel(rates):
    # Rows of input Pauli coordinates (1,x,y,z) multiply from the left.
    t, a, b, c, h = rates.T
    m = np.column_stack([t, 2 * (c - b) / np.sqrt(3), -2 * h / np.sqrt(3), 2 * a - t])
    m[1:] -= m[0]
    return m


def bound(column, target):
    return abs(column[0] - target) + np.linalg.norm(column[1:] - column[0])


def panel(key, f):
    u, lower, v, p = rf.apparatus(key, f)
    short = [np.linalg.norm(x[:, 0]) ** 2 for x in histories(u, lower, v)]
    a = np.array(
        [
            rf.returns(u, lower, v, "local", r.Q @ x @ r.Q.T, HORIZONS[-1])
            for x in PILOTS
        ]
    )
    h = r.md.response(key, f)
    final = r.Q.T @ h["delayed"] @ r.Q
    gain = r.coordinates(final) / 2
    table = {}
    for age in HORIZONS:
        rates = np.array([readout(x) for x in a[:, :age].sum(axis=1)])
        m = channel(rates)
        sigma = np.linalg.norm(m[1:, 1:], ord=2)
        miss = 1 - m[0, 0] + np.linalg.norm(m[1:, 0])
        after = np.linalg.matrix_power(m, 6)
        pilots = r.coordinates(PILOTS) @ after
        completed = pilots[:, 0]
        odd = (completed + pilots[:, 3]) / 2
        delay = pilots @ gain
        table[str(age)] = dict(
            first=rates,
            partial_norm=sigma,
            missing=miss,
            six_by_pilot=np.column_stack([completed, odd, delay]),
            six_errors=[
                bound(completed, 1),
                bound(odd, 0.5),
                bound(delay, p.trace().real / 2),
            ],
        )
    return dict(short=short, price=p.trace().real / 2, horizons=table)


def clean(x):
    if isinstance(x, dict):
        return {k: clean(v) for k, v in x.items()}
    if isinstance(x, (list, np.ndarray)):
        return [clean(v) for v in x]
    if isinstance(x, (float, np.floating)):
        return round(float(x), 10)
    return x


def report():
    key, homes = r.v.find(r.md.GROUP)
    return clean(
        dict(
            group=r.md.GROUP,
            homes=homes.tolist(),
            manifest_sha256=r.v.o.ci.g.PIN,
            pilots=["equal", "+X", "+Y", "+Z"],
            history=["000", "001 then 000", "111 then 000"],
            first_columns=["match", "odd02", "odd23", "odd30", "ordered"],
            six_columns=["completed", "odd02", "delayed excess"],
            fields={str(f): panel(key, f) for f in r.v.FIELDS},
        )
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
