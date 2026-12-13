"""Identify the clamped quadratic work derivative with two electric means."""

import argparse
from fractions import Fraction as Q
import json
from pathlib import Path

from sympy import Matrix, zeros

from .. import read as pump

HERE = Path(__file__).resolve().parent
DELTA = Q(1, 16)


def score(p, C, A, d, change, weight):
    # Canonical variables are E and Phi=AB. The pressure assay uses the
    # ticket whose first electric displacement is zero.
    q = zeros(C.cols, 1)
    q[0], q[1] = 1, -1
    assert C * q == d and C.T * d == 6 * q
    E = zeros(C.rows, 1)
    flux = -114 * q
    X = []
    G = Matrix.ones(C.rows, 1)
    H = A.inv().diagonal().T
    if change == "one_seam":
        G[0] += weight
    elif change == "opposite_faces":
        H[0] += weight
        H[1] -= weight
    elif change in ("uniform_magnetic", "balanced"):
        H[0] += weight
        H[1] += weight
        if change == "balanced":
            G = G / (1 + weight)
    elif change == "outer":
        for i in range(C.rows):
            if not d[i]:
                G[i] += weight * (i % 5 - 2)
        for j in range(2, C.cols):
            H[j] *= 1 + weight * (j % 7 - 3)
    else:
        assert change == "original"
    assert min(G) > 0 and min(H) > 0
    for _ in range(2):
        # Every nonzero contact before the two advances is between
        # complete columns. This suffices even on a leaking control.
        assert all(
            not x or min(a, b) >= 0
            for x, a, b in zip(E, p["left"], p["right"], strict=True)
        )
        flux -= C.T * (G.multiply_elementwise(E)) / 3
        E += C * (H.multiply_elementwise(flux)) / 3
        X.append(Q(d.dot(E) / 12))
    leak = E - X[-1] * d
    return X, X[1] / X[0], Q(leak.dot(leak))


def run(full=False):
    data = json.loads((pump.HERE / "readings.json").read_bytes())
    assert pump.run(full) == data
    ticket = data["survey"]["tickets"][1]
    assert ticket["electric"] == ["0", "-38", "-152/3"]
    p, C, A = pump.chart()
    _, d = pump.drives(C, A)
    assert d[0] == 1 and C[:, 0].dot(C[:, 1]) == 0
    rows = {}
    for change, expected in (
        ("original", 0),
        ("outer", 0),
        ("one_seam", -Q(1, 18)),
        ("opposite_faces", 0),
        ("uniform_magnetic", -Q(2, 3)),
        ("balanced", 0),
    ):
        (m, minus, leak_low), (v, plus, leak_high) = [
            score(p, C, A, d, change, s * DELTA) for s in (-1, 1)
        ]
        diff = (plus - minus) / (2 * DELTA)
        assert min(abs(m[0]), abs(v[0])) > 35 and max(abs(minus), abs(plus)) < Q(7, 5)
        assert diff == expected
        if change in ("original", "outer"):
            assert m == v == [-38, -Q(152, 3)] and leak_low == leak_high == 0
        if change == "balanced":
            assert v != m and leak_low == leak_high == 0
        if change == "opposite_faces":
            assert (
                plus == minus == Q(4, 3) - Q(2, 3) * DELTA**2
                and min(leak_low, leak_high) > 0
            )
        rows[change] = dict(
            negative=list(map(str, m)),
            positive=list(map(str, v)),
            ratio=[str(minus), str(plus)],
            leak_squared=[str(leak_low), str(leak_high)],
            derivative=str(diff),
            minus_clock_work_derivative=str(Q(3249, 5) * diff),
        )
    # Resolution of the centered comparison for the specified exact controls.
    eps = Q(1, 256)
    error = eps * (1 + Q(7, 5)) / (35 - eps) * Q(3249, 5) / DELTA
    assert error < Q(14, 5)
    return dict(
        release=data["release"],
        run=data["run"],
        manifest_sha256=data["manifest_sha256"],
        ticket=ticket,
        control_size=str(DELTA),
        absolute_error_per_signed_mean=str(eps),
        price_error_bound=str(error),
        tests=rows,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = run(args.full)
    if args.verify:
        assert result == json.loads((HERE / "readings.json").read_text())
        print("Verified both waits and the five response controls.")
    else:
        print(json.dumps(result, indent=2))
