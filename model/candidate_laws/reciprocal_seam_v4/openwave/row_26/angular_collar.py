"""Nested angular readings with a public pair or triple flag on fresh copies."""

from functools import cache
from itertools import combinations
import json
from pathlib import Path

import sympy as sp

from . import two_units as u

n = u.n
OUT = Path(__file__).with_suffix(".json")
R = sp.Rational
FLAG = R(3, 4)
# Dimension rows 1 to 4. Columns are a,w and coefficients of log 2,log 3 in Z.
STATS = sp.Matrix.hstack(
    sp.Matrix([R(d, d + 1) for d in range(1, 5)]),
    sp.Matrix([32, 48, 58, 65]) / 512,
    sp.Matrix([[0, 0], [1, 0], [0, 1], [2, 0]]),
)
PAIR = sp.diag(R(1, 6), R(1, 3)) * sp.Matrix([[1, 2, 3, 0], [1, 2, 0, 0]])
TRIPLE = sp.diag(R(1, 10), R(1, 8), 1) * sp.Matrix(
    [[1, 2, 3, 4], [1, 4, 3, 0], [1, 0, 0, 0]]
)
P = sp.Matrix([[2, 1]]) * PAIR * STATS / 3
T = sp.Matrix([[10, 16, 1]]) * TRIPLE * STATS / 27
W0 = P[1] + FLAG * (T[1] - P[1])


@cache
def shifts():
    """Actual changes of odd rates and sector weights on two steady launches."""
    basis = sp.Matrix(u.axes()["drive_for_unit_step"])
    real, _ = n.powers()
    waves = [
        42 * real[i] - int(real[i].trace()) * n.EYE.astype(object) for i in (1, 5, 2, 4)
    ]
    turns = u.readings() * basis
    cases = {}
    for i, end in enumerate(n.REGIONS):
        edges = ["".join(e) for e in combinations(end, 2)]
        odd = (
            sp.Matrix(
                [
                    [R(-int((x * n.swap(e).T).sum()), 2 * 42**2 * n.DEN) for x in waves]
                    for e in edges
                ]
            )
            * basis
        )
        cases[end] = {}
        for name, col in (
            ("local_ternary", sp.eye(4)[:, 2 * i + 1]),
            ("binary_control", sp.Matrix([2, 0, 1, 0]) / 3),
        ):
            dx, dw = turns[2 * i : 2 * i + 2, :] * col
            rates = odd * col
            assert sum(rates) == -3 * dx
            dp = u.sectors(dx, dw).T
            cases[end][name] = (dp, dict(zip(edges, rates, strict=True)))
    return cases


def readings(dp, do):
    """Restoring the same mean w by changing the flag, before revealing the outcome."""
    p = sp.Matrix([[-do, do]]) * PAIR * STATS
    t = dp * TRIPLE * STATS
    raw = p + FLAG * (t - p)
    dflag = -raw[1] / (T[1] - P[1])
    slope = raw + dflag * (T - P)
    assert slope[1] == 0
    endpoints = []
    for sign in (-1, 1):
        left, right = P + sign * p, T + sign * t
        lam = (W0 - left[1]) / (right[1] - left[1])
        assert 0 < lam < 1 and ((1 - lam) * left + lam * right)[1] == W0
        endpoints.append(lam)
    return dict(
        odd_change=do,
        flag_slope=dflag,
        flag_minus_plus=endpoints,
        area_slope=slope[0],
        score_log2_log3=list(slope[2:]),
    )


def report():
    out = {}
    for end, arms in shifts().items():
        out[end] = {
            name: {e: readings(dp, o) for e, o in odds.items()}
            for name, (dp, odds) in arms.items()
        }
    return dict(
        release=n.reg.RELEASE,
        manifest_sha256=n.reg.DIGEST,
        scope="Supplied nested flag and continuous angular means at sweep boundaries",
        columns=["area", "volume", "log2", "log3"],
        pair=list(P),
        triple=list(T),
        collar=list(T - P),
        triple_probability=FLAG,
        volume=W0,
        ends=out,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, default=str) + "\n")
