"""Two local repeat counters read a six-holder conserved mean in 26 counts."""

import json
from math import lcm
from pathlib import Path

import numpy as np
from sympy import Matrix

from . import junction as j
from .live_source import repeat_effect

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**10
INDEX = (
    3,
    4,
    5,
    7,
    11,
    12,
    15,
    16,
    17,
    18,
    20,
    21,
    23,
    24,
    25,
    29,
    30,
    31,
    33,
    37,
    38,
    39,
    42,
    43,
)
PHASE = (0, 0, 1, 1, 2)
# The same weights for all contacts in each sweep.
HALF = [
    65536,
    -172032,
    329728,
    -426240,
    535488,
    -529920,
    495128,
    -326712,
    237326,
    -109530,
]
COMMON = HALF + [123945] + HALF[::-1]
SMOOTH = np.convolve(COMMON, [1, 3, 3, 1]).tolist()


def integer_bank():
    """Rows represent 2^120 times the at-contact odd projectors at launch."""
    v = np.eye(6, dtype=int)
    maps = [v - np.outer(v[a] - v[b], v[a] - v[b]) for a, b in j.EDGES]
    # Each pullback multiplies the numerator scale by two.
    out = []
    for k in range(120):
        x, y = (v - maps[k % 5]).astype(object), np.zeros((6, 6), dtype=object)
        for i in reversed(range(k)):
            perm = maps[i % 5].argmax(axis=0)
            both = np.ix_(perm, perm)
            x, y = (
                x + x[both] + y[perm, :] - y[:, perm],
                y + y[both] + x[:, perm] - x[perm, :],
            )
        out.append(np.r_[x.ravel(), y.ravel()] * 2 ** (119 - k))
    return np.array(out, dtype=object)


def design(bank, support):
    totals = bank.reshape(24, 5, -1).sum(axis=1)
    exact = np.array(COMMON, dtype=object) @ totals[:21]
    assert np.array_equal(exact, np.array(COMMON, dtype=object) @ totals[1:22])
    # Support chosen by exploratory linear programming. Solve only this
    # square-rank system. No rounded equations enter the returned schedule.
    a = Matrix(bank[list(support)].T.tolist())
    weights, params = a.gauss_jordan_solve(Matrix(exact.tolist()))
    assert not params.rows
    weights = weights / sum(COMMON)
    assert sum(weights) == 5
    denom = lcm(*(int(v.q) for v in weights))
    return denom, [int(v * denom) for v in weights]


def positions():
    sector, words = j.sector_data((2, 1, 1, 1, 1, 1))
    order = np.where(words == 2)[1].argsort()
    v = np.eye(6, dtype=complex)[order]
    start = {str(i): x for i, x in zip(j.HOLDERS, v, strict=True)}
    for sign, name in ((1, "plus_i"), (-1, "minus_i")):
        start[name] = (v[0] + sign * 1j * v[-1]) / np.sqrt(2)
    return sector, order, start


def read():
    bank = integer_bank()
    denom, weights = design(bank, INDEX)
    assert min(weights) > 0
    divisor, signed = design(bank, range(24))
    sector, order, starts = positions()
    meters = [repeat_effect(b in (1, 3)) for _, b in j.EDGES]
    cases = {}
    for tag, source in starts.items():
        rates = []
        last = -1
        for n in range(120):
            i, e = divmod(n, 5)
            t = 3 * i + PHASE[e]
            if t != last:
                v = sector.evolve(t, source)[order]
                last = t
            a, b = j.EDGES[e]
            # The tag is either elsewhere, or coherent across these two seats.
            u = np.zeros(9, dtype=complex)
            u[3], u[1] = v[a], v[b]
            r = np.outer(u, u.conj())
            r[0, 0] = 1 - np.vdot(u, u).real
            rates.append(np.vdot(meters[e], r).real)
        rates = np.asarray(rates)
        mean = rates[list(INDEX)] @ (np.array(weights, dtype=float) / (5 * denom))
        fast = (3 - 4 * rates[:24]) @ np.array(signed) / divisor
        first = (3 - 4 * rates[:5]).sum()
        long = np.average((3 - 4 * rates).reshape(24, 5).sum(axis=1), weights=SMOOTH)
        duration = 5 * (3 - 4 * mean)
        assert max(abs(duration - long), abs(duration - fast)) < 1e-11
        cases[tag] = dict(
            first_24=pack(rates[:24]),
            first_total=pack(first),
            repeats=pack(rates[list(INDEX)]),
            pooled=pack(mean),
            price=pack(duration),
            by_sweep=pack(long),
            signed=pack(fast),
        )
    return dict(
        chart=j.chart(),
        unit=UNIT,
        readers=[290, 483],
        tickets=[
            [3 * (n // 5) + PHASE[n % 5] + 1, n % 5, str(w)]
            for n, w in zip(INDEX, weights, strict=True)
        ],
        total=str(5 * denom),
        signed_weights=signed,
        divisor=divisor,
        common=SMOOTH,
        cases=cases,
        rest_energy=None,
    )


def pack(x):
    return np.rint(UNIT * np.asarray(x)).astype(int).tolist()


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
