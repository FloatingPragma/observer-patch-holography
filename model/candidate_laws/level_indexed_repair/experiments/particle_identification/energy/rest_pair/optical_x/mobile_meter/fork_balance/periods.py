"""The independent stock columns, and phase contrasts at finite detector resolution."""

from fractions import Fraction as F
from math import pi, sin
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "single_redemption/read.py"))
C, N, T, M, Z, P, W, Y = LAB["CREW"]
OUT = LAB["OUT"]
ANCHORS = (T, Z, C, N)


def run():
    counts, _ = LAB["S"]["certify"]()
    columns, gains = LAB["standards"]()
    h = {u: {v: F(c[v], 2466) for v in OUT} for u, c in counts.items()}
    assert set(columns) == {*ANCHORS, P, Y}
    rank = run_path(str(HERE.parent / "single_redemption/integrality/calibration.py"))[
        "rank"
    ]
    assert rank([[h[u][v] for v in OUT] for u in columns]) == 6
    for v in OUT:
        for u, col in columns.items():
            assert h[u][v] == F(col[v], 822)
        assert h[M][v] == 3 * h[C][v] - h[Z][v] - h[T][v]
        assert h[W][v] == 3 * h[N][v] - h[P][v] - h[Z][v]

    def response(weights):
        return {
            u: sum(q * weights.get(v, 0) for v, q in row.items())
            for u, row in h.items()
        }

    installed = response(gains)
    half = dict(zip(OUT, (-2, 1, F(-5, 2), 3, -3, -3, 0, 1, 2), strict=True))
    alternate = response(half)
    assert all(installed[u] == alternate[u] for u in ANCHORS)
    assert (alternate[P], alternate[Y]) == (F(1, 2), F(1, 2))
    assert all(x.denominator == 1 for x in installed.values())

    # Raise P by d, lower W by d and leave every other worker fixed. Shared
    # P/T exit and one sibling of each of T, W and Y can supply these changes.
    peers = LAB["G"]["PEERS"]
    (shared,) = set(peers(T)) & set(peers(P)) & set(OUT)
    (outer_t,) = (set(peers(T)) & set(OUT)) - {shared}
    adjust = {
        shared: 3,
        outer_t: -3,
        min(set(peers(W)) & set(OUT)): -3,
        min(set(peers(Y)) & set(OUT)): -1,
    }
    change = response(adjust)
    assert change == {u: int(u == P) - int(u == W) for u in h}
    for k in (1, 2, 3, 8, 16, 64, 1024):
        weights = {v: gains.get(v, 0) + F(adjust.get(v, 0), 2 * k) for v in OUT}
        measured = response(weights)
        assert all(measured[u] == installed[u] for u in (*ANCHORS, Y))
        assert (k * measured[P]) % 1 == F(1, 2)
        dark = sin(pi / (2 * k)) ** 2 / 2
        print(f"{k:4d} possible deposits: ideal minimum mean dark fraction {dark:.8g}")
    print(
        "Checked six independent 822-input purchases, all nine coefficients of both balances,"
    )
    print(
        "two sharp half alternatives and exact attainability of the resolution bound."
    )


if __name__ == "__main__":
    assert __debug__
    run()
