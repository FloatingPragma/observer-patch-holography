"""One parked source, a band of electric records and an independent angle."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

from sympy import Matrix, diag, eye

from .. import read as one

HERE = Path(__file__).resolve().parent


def band(n, s, kick=True):
    # Rational coordinates x, z with blank variances 1, 1/5.
    # Each extra pair is a blank meter. Only the first pair carries a signal.
    frame = eye(2 * n + 2)
    x, z = frame.row(0), frame.row(1)
    rows = []
    for j in range(n):
        rows.append(x + s * frame.row(2 * j + 2))
        if kick:
            z = z - frame.row(2 * j + 3) / s
        x, z = (2 * x + 5 * z) / 3, (2 * z - x) / 3
    return Matrix.vstack(*rows, x)


def bracket(L):
    J = diag(*([Matrix([[0, 1], [-1, 0]])] * (L.cols // 2)))
    return L * J * L.T


def gain(L):
    V = diag(*([1, Q(1, 5)] * (L.cols // 2)))
    C = L * V * L.T
    signal = L[:, :2]
    return Q((C.inv() * signal * V[:2, :2] * signal.T).trace())


def reading(n, s):
    L = band(n, s)
    assert bracket(L).is_zero_matrix
    assert gain(L) == 1
    # Filter with the signed offsets from the center of this band.
    # Clock stretching or an invertible change of the outputs preserves gain.
    offsets = Matrix([[2 * j - n for j in range(n + 1)]])
    affine, partial = gain(offsets * L), gain(L[:-1, :])
    assert 0 <= affine <= 1 and 0 <= partial < 1
    false = band(n, s, False)
    assert bracket(false)[0, 1] == Q(5, 3) and gain(false) > 1
    return {
        "intervals": n,
        "width": str(s),
        "all": 1,
        "without_terminal": str(partial),
        "signed_offsets_only": str(affine),
        "invalid_without_kicks": str(gain(false)),
    }


def endpoint_test():
    # One meter followed by free waits and one final reading. In the
    # symmetrized blank covariance the conjugate meter variables are orthogonal.
    pairs = [(1, 4), (2, 6)]

    def odds(j):
        return Q(j, 10 - j)

    assert [odds(j) / odds(i) for i, j in pairs] == [6, 6]
    assert odds(2) / odds(1) == odds(6) / odds(4) == Q(9, 4)
    V = diag(1, Q(1, 5), 1, Q(1, 5))
    step = Matrix([[2, 5], [-1, 2]]) / 3
    for s in (Q(1, 2), Q(2)):
        first = Matrix([[1, 0, s, 0]])
        kicked = Matrix([[1, 0, 0, 0], [0, 1, 0, -1 / s]])
        result = []
        for i, j in pairs:
            last = (step ** (j - i) * kicked).row(0)
            assert bracket(first.col_join(last)).is_zero_matrix
            assert max((first * V * first.T)[0], (last * V * last.T)[0]) <= 5
            result.append(Q((first * V * last.T)[0]))
        assert result == [Q(-22, 27), Q(-79, 81)]
    assert 32767 * one.STEP > 51
    err = one.STEP / 2 + Q(1, 10**26)
    assert 2 * Q(9, 4) * err + err**2 < Q(36, 10000)
    assert Q(13, 81) - 2 * Q(36, 10000) > Q(15, 100)
    return {
        "endpoints": [0, 10],
        "pairs": [list(pair) for pair in pairs],
        "odds_ratio": 6,
        "blank_cross_moments": [str(x) for x in result],
        "absolute_magnitude_gap": "13/81",
        "finite_magnitude_gap_above": "0.15",
    }


def run(full=False):
    raw = (one.HERE / "readings.json").read_bytes()
    doc = json.loads(raw)
    assert doc == one.run(full)
    # Check the exact band coordinates directly on the shift list.
    shifts = Matrix.zeros(2)
    for p, y, w in doc["source"]["signed_centres"]:
        u = Matrix([p + y, y - Q(p, 5)])
        shifts += Q(w) * u * u.T
    assert shifts == (2 * one.W * 648 / Q(5)) * diag(1, Q(1, 5))
    # Deliberately loose lower bounds for the two-cut discrepancies, in nats.
    # cos(4/5) >= 1-(4/5)^2/2 > 2/3 and pi > 3.
    assert 1 - Q(4, 5) ** 2 / 2 > Q(2, 3)
    assert 322 * (3 * Q(4, 5) / 2 - Q(2, 3)) - Q(84, 1000) > 171
    assert 322 * (Q(3, 2) - 1) * Q(4, 5) > 128
    return {
        "release": doc["release"],
        "run": doc["run"],
        "manifest_sha256": doc["manifest_sha256"],
        "single_read_sha256": sha256(raw).hexdigest(),
        "joint_gain_unit_nats": doc["source"]["score_nats"],
        "endpoint_test": endpoint_test(),
        "gains": [reading(n, s) for n in (1, 2, 4, 8) for s in (Q(1, 2), Q(2))],
        "two_axis_code_max_error_nats": "0.084",
        "at_least_one_cut_error_above_nats": {"coded_band": 171, "free_angle": 128},
    }


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    parser.add_argument("--full", action="store_true")
    opts = parser.parse_args()
    data = run(opts.full)
    if opts.verify:
        assert data == json.loads((HERE / "readings.json").read_text())
        print("Verified one-copy history and angle comparisons.")
    else:
        print(json.dumps(data, indent=2))
