"""A four-insertion score from sharp starts, presence filters and local turns."""

import json
from pathlib import Path

import numpy as np

from . import screen_return as s

OUT = Path(__file__).with_suffix(".json")

# (turns, link starts), or (0, sites that must be empty).
# Local sites 2..5 are the four screen-return taps.
FAN = [(1, (1,)), (1, (0, 2))]
ROUTE = [(2, (2, 0)), (2, (1,))]
E = FAN + [(0, (1, 3))] + ROUTE
D = FAN + [
    (0, (0, 2)),
    (2, (3,)),
    (2, (4,)),
    (1, (1, 5)),
    (1, (0, 2, 4, 6)),
    (0, (1, 3, 5, 7)),
    (2, (2, 0, 5)),
    (2, (1,)),
]


def apply(v, program, reverse=False):
    """Failed filters score zero. Keep the successful amplitude unnormalized."""
    v = v.copy()
    for turns, sites in reversed(program) if reverse else program:
        if not turns:
            v[list(sites)] = 0
            continue
        pairs = np.array([[j, j + 1] for j in sites])
        for _ in range((-turns if reverse else turns) % 4):
            v[pairs] = s.A * v[pairs] + s.B * v[pairs[:, ::-1]]
    return v


def experiment(h):
    size, tap = s.field.geometry(h)
    window = slice(tap - 2, tap + 6)
    starts = np.stack(
        [apply(np.eye(8, dtype=complex)[:, 1], p) for p in (E, D)], axis=1
    )
    v = np.zeros((size, 2), complex)
    v[window] = starts
    rates = np.empty((h + 1, 2))
    for n in range(h + 1):
        for j, p in enumerate((E, D)):
            rates[n, j] = abs(apply(v[window, j], p, True)[1]) ** 2
        if n < h:
            for shift in (0, 1):
                u = v[shift : size - shift].reshape(-1, 2, 2)
                u[:] = s.A * u + s.B * u[:, ::-1]
    return starts, rates


def report():
    h = s.field.HORIZON
    starts, rates = experiment(h)
    proposal = s.ordered(s.apparatus(h))
    success = np.prod(rates, axis=1)
    q = success / success[0]
    return dict(
        horizon=h,
        launch=np.sum(abs(starts) ** 2, axis=0).tolist(),
        scrambled_zero=float(np.prod(np.sum(abs(starts) ** 4, axis=0))),
        max_error=float(max(abs(q - abs(proposal) ** 2))),
        samples=[
            dict(
                n=n,
                separate=rates[n].tolist(),
                joint=float(success[n]),
                ordered=float(q[n]),
                wick=float(1 + 2 * abs(proposal[n]) ** 2),
            )
            for n in s.SAMPLES
        ],
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
