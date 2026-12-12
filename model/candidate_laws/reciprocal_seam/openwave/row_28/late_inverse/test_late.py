"""Independent inverse, detector and geometry checks on saved late records."""

import json
from fractions import Fraction as Q
from pathlib import Path

import sympy as sp
from mpmath import mp

from model.candidate_laws.reciprocal_seam.openwave.row_28.late_inverse import (
    inverse,
    radial,
)

DATA = json.loads((Path(__file__).parent / "late.json").read_bytes())
GEO = json.loads((Path(__file__).parent / "radial.json").read_bytes())


def test_middle_and_rank_from_positions():
    """Use the published coefficients on shifted windows, withholding the middle."""
    failures = []
    for arm in DATA["arms"]:
        right, mid, left = [[Q(x) for x in a] for a in arm["oriented_increments"]]
        # J_12=-1/9, J_11=2/3. A missed centre reading would break this.
        for j in range(1, 29):
            z = 9 * (right[j - 1] + right[j + 1]) - 12 * right[j]
            if z != mid[j]:
                failures.append(j)
        assert arm["rank"] in (0, 1, 2, 3)
        if arm["rank"] == 3:
            sol = inverse.fit(
                [sp.Rational(x) for x in right[11:20]],
                [sp.Rational(x) for x in left[14:17]],
            )
            assert list(map(str, sol["p"])) == DATA["solution"]["p"]
            assert list(map(str, sol["q"])) == DATA["solution"]["q"]
    assert not failures


def test_unequal_couplings_and_unknown_gain():
    """A different passive chain should be recovered exactly on its own echoes."""
    J = sp.Matrix(
        [
            [1, -sp.Rational(1, 8), 0],
            [-sp.Rational(1, 8), sp.Rational(2, 3), -sp.Rational(1, 5)],
            [0, -sp.Rational(1, 5), 1],
        ]
    )
    records = [sp.Matrix([1, 0, 0]), sp.Matrix([3, 1, -1])]
    for _ in range(10):
        records.append((2 * sp.eye(3) - J) * records[-1] - records[-2])
    a, b, c = sp.Matrix.hstack(*records).tolist()
    sol = inverse.fit([5 * x for x in a[:9]], [2 * x for x in c[3:6]])
    assert inverse.model(sol["p"], sol["q"]) == (J, sp.Rational(2, 5))
    assert inverse.forecast(J, a[:6], 12) == [a, b, c]


def test_uniform_end_cannot_match_and_clocks_differ():
    with mp.workdps(210):
        for name, r in GEO["panels"].items():
            h = mp.mpf(r["pitch_over_radius"])
            S, e, rate = radial.shell(h, 24)
            assert 0 < S[0] < S[1] < S[2]
            assert e[0] < e[1] and bool(min(e) >= 0) == r["passive"]
            if name != "flat":
                assert rate[0] > rate[1] > rate[2]
            # Independent angular contrast removes both arbitrary supports.
            L = 24 * 25
            diff = []
            for i, rest in enumerate([1 + e[0], 2, 1 + e[1]]):
                low = rest + L / S[i] ** 2
                high = rest + 25 * 26 / S[i] ** 2
                assert abs(low - 6) < mp.mpf("1e-160")
                diff.append((high - low) ** (-mp.mpf("0.5")))
            assert abs((diff[0] + diff[2]) / (2 * diff[1]) - mp.cosh(h)) < mp.mpf(
                "1e-160"
            )
