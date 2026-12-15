"""Recover invariant six-holder comparisons from a single holder's two records."""

from functools import lru_cache
from itertools import product
import json
from pathlib import Path

import numpy as np
import sympy as sp
from . import bend_action as act, moving_source as m

OUT = Path(__file__).with_suffix(".json")
TYPES = np.array(
    [[6, 0, 0], [5, 1, 0], [4, 2, 0], [4, 1, 1], [3, 3, 0], [3, 2, 1], [2, 2, 2]],
    dtype=np.int64,
)
FIVE = np.array(list(product(range(3), repeat=5)))
SIX = np.array(list(product(range(3), repeat=6)))
WEIGHTS = np.prod(TYPES[:, FIVE], axis=2).T
SCHEDULES = {
    "one": ("B1", "B2", "B3", "B4", "B5", "B6"),
    "early": ("A1", "A2", "A3", "A4", "A5cross", "B5"),
    "later": ("B9", "B11", "B13", "B14", "B15", "B16"),
    "other": ("A1", "A2", "A3", "A4", "A6", "A7"),
}


def patterns(letters):
    return np.sort(np.stack([(letters == j).sum(axis=1) for j in range(3)], axis=1))[
        :, ::-1
    ]


def bins():
    """Columns are six draws on each of the seven diagonal product probes."""
    groups = patterns(SIX)
    mask = np.stack([np.all(groups == v, axis=1) for v in TYPES])
    return sp.Matrix(mask @ np.prod(TYPES[:, SIX], axis=2).T) / 6**6, sp.Matrix(
        mask.sum(axis=1)
    )


def moments():
    rows = []
    for v in TYPES:
        x = sp.Rational(int(sum(v**2)), 36)
        y = sp.Rational(int(sum(v**3)), 216)
        rows.append([1, x, y, x * x, x * y, y * y, x**3])
    return sp.Matrix(rows).T


def visits(operator, e):
    """Unnormalised I+i Swap on the two output slots."""
    x = operator.reshape((3,) * 6 + (729,))
    return operator + 1j * x.swapaxes(e, e + 1).reshape(729, 729)


def coefficients(operator, count, receiver):
    """Sum the 31 settings exactly over all five other input and output letters."""
    # Stripping the launch slot and the receiver gives 3 x 3 blocks V[a,b].
    axes = [receiver, 8]
    axes += [k for k in range(12) if k not in axes]
    blocks = operator.reshape((3,) * 12).transpose(axes).reshape(3, 3, 243, 243)
    # Each V entry is a Gaussian integer, norm <= 2^(count/2).
    # All weighted sums are nonnegative, bounded by 20*6^6*2^count.
    assert count <= 40

    def energy(x):
        return np.sum(x * x, axis=-2)

    def contribution(q):
        off = energy(q)
        answer = np.zeros(7, dtype=np.int64)
        for pat in range(1, 8):
            S = [r for r in range(3) if pat >> r & 1]
            response = energy(sum(q[a, a] for a in S))
            for a in S:
                for b in S:
                    if a != b:
                        response += off[a, b]
            # After including the initial yes the three support weights,
            # per subset, become (3,1,1)/20 in the scaled reading.
            answer += (
                (3 if len(S) == 1 else 1)
                * (response @ WEIGHTS)
                * TYPES[:, S].sum(axis=1)
            )
        return answer

    numer = contribution(blocks.real.astype(np.int64)) + contribution(
        blocks.imag.astype(np.int64)
    )
    return sp.Matrix([list(numer)]) / (20 * 6**6 * 2**count)


@lru_cache(maxsize=1)
def readings():
    tables = {"unit": sp.ones(1, 7)}
    for start in "AB":
        U = np.eye(729, dtype=complex)
        n = 0
        for k in range(1, (7 if start == "A" else 16) + 1):
            for e in range((k + (start == "B")) % 2, 5, 2):
                U = visits(U, e)
                n += 1
            tables[start + str(k)] = coefficients(U, n, 2)
            if start == "A" and k == 5:
                tables["A5cross"] = coefficients(U, n, 3)
    return tables


def matrix(schedule):
    return sp.Matrix.vstack(*(readings()[k] for k in ("unit", *SCHEDULES[schedule])))


def arms(start):
    """Two classical mixtures agreeing through six or five successive returns."""
    last = {"A": 6, "B": 5}[start]
    rows = sp.Matrix.vstack(
        readings()["unit"], *(readings()[start + str(k)] for k in range(1, last + 1))
    )
    (v,) = rows.nullspace()
    weight = v * sp.ilcm(*[x.q for x in v])
    return tuple(sp.Matrix([max(0, s * x) for x in weight]) for s in [1, -1])


def scale(matrix):
    return max(sum(abs(x) for x in row[1:]) for row in matrix.tolist())


def pack(x):
    return [[str(value) for value in row] for row in x.tolist()]


def report():
    m.survey()
    H, multiplicity = bins()
    D = moments()
    result = {}
    for name, calendar in SCHEDULES.items():
        inv = matrix(name).inv()
        result[name] = dict(
            records=calendar,
            moments=pack(D * inv),
            words=pack(H * inv),
            moment_gain=str(scale(D * inv)),
            word_gain=str(scale(H * inv)),
        )
    controls = {}
    for start in "AB":
        cases = []
        for counts in arms(start):
            mix = counts / sum(counts)
            cases.append(
                dict(
                    counts=[int(x) for x in counts],
                    words=pack(H * mix),
                    moments=pack(D * mix),
                    observations={k: str((v * mix)[0]) for k, v in readings().items()},
                )
            )
        controls[start] = cases
    return dict(
        level=4,
        release="20261203-electric-seams-v1",
        seed=2026120113,
        manifest_sha256=act.MANIFEST,
        holders=act.HOLDERS,
        initial_holder=290,
        second_holder_cross=481,
        types=TYPES.tolist(),
        multiplicity=[int(x) for x in multiplicity],
        calibration={k: pack(v)[0] for k, v in readings().items()},
        response={k: pack(v * D.inv())[0] for k, v in readings().items()},
        decoders=result,
        controls=controls,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
