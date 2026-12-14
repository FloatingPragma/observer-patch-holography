"""One oriented pair of transfer factors and its local phase response."""

from itertools import permutations
import json
from pathlib import Path
import numpy as np

from . import six_radii as s

OUT = Path(__file__).with_suffix(".json")
F = s.B @ s.A
UNIT = 192


def determinant(rows):
    """Small signed permutation expansion, using Python integers."""
    return sum(
        (-1) ** sum(i > j for k, i in enumerate(p) for j in p[k + 1 :])
        * int(np.prod([row[i] for row, i in zip(rows, p, strict=True)], dtype=object))
        for p in permutations(range(len(rows)))
    )


def changes():
    # Terminal link tests on fresh copies. The last four use an isolated
    # half turn before reading the neighbouring odd rate.
    def terms(v):
        def odd(j, w):
            z = w[j] - w[j + 1]
            return (z.real**2 + z.imag**2) / 2

        rates = [odd(j, v) for j in (0, 1, 3, 4)]
        for a, b in ((1, 0), (1, 2), (3, 2), (3, 4)):
            rates.append(odd(b, s.T[a] @ v))
        return 2 * np.array(rates) / np.vdot(v, v).real

    a, b, c = s.EYE[:3]
    raw = np.array([terms(F @ v) - terms(v) for v in [*s.EYE[:5], a + b, b + c]])
    scaled = 16 * raw
    assert np.array_equal(scaled, np.rint(scaled))
    rows = np.rint(scaled).astype(int)
    assert not rows.sum(axis=1).any()
    return rows.tolist()


def trial(rho):
    # Terminal experiment with x=y=-1. Every inverse is three half turns.
    def hit(sequence):
        out = rho
        for j in sequence:
            out = s.T[j] @ out @ s.T[j].conj().T
        return out[2, 2].real

    next_rho = s.A @ rho @ s.A.conj().T
    q = s.scores(rho)[0][2]
    other = s.scores(next_rho, 0)[0][2]
    values = dict(
        active_A=np.trace(s.P[1] @ rho).real,
        active_B=np.trace(s.P[2] @ next_rho).real,
        outward=q,
        returning=other,
        energy=(q + other) / 2,
        flux=(q - other) / 2,
        ordinary=hit([1, 3, 0, 2, 4]),
        omit_active=hit([3, 0, 4]),
        both_offsets=hit([2, 2, 2, 3, 1, 1, 1, 0, 4]),
    )
    assert all(abs(v * UNIT - round(v * UNIT)) < 1e-12 for v in values.values())
    return {k: round(v * UNIT) for k, v in values.items()}


def read():
    rows = changes()
    cases = {name: trial(rho) for name, rho in s.launches()}
    for sign, name in ((1, "plus_i"), (-1, "minus_i")):
        v = s.EYE[1] + sign * 1j * s.EYE[3]
        cases[name] = trial(np.outer(v, v.conj()) / 2)
    return dict(
        chart=s.chart(),
        changes_times_16=rows,
        minor=determinant([r[:7] for r in rows]),
        units_per_one=UNIT,
        receiver=290,
        cases=cases,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
