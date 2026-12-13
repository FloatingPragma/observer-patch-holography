"""Exact linear design for the stationary lapse and two-way optical projections."""

import argparse
from itertools import combinations_with_replacement
import json
from pathlib import Path

from sympy import Matrix, Rational, diag, sqrt

HERE = Path(__file__).resolve().parent
PAIRS = tuple(combinations_with_replacement(range(4), 2))
R = sqrt(3)
U = Matrix(
    [
        [1, 0, 0, 0],
        [2, 0, 0, R],
        [2, 0, 0, -R],
        [2, R, 0, 0],
        [2, -R / 2, Rational(3, 2), 0],
        [2, -R / 2, Rational(-3, 2), 0],
    ]
)
METRIC = diag(-1, 1, 1, 1)


def packed(tensor):
    """Coefficients for contraction against the ten independent symmetric entries."""
    return [(1 if i == j else 2) * tensor[i, j] for i, j in PAIRS]


def design(probes):
    return Matrix([packed(probes.row(i).T * probes.row(i)) for i in range(probes.rows)])


def run():
    for i in range(U.rows):
        row = U.row(i)
        assert row[0] > 0 and (row * METRIC * row.T)[0] == -1
    table = design(U)
    null = Matrix([1, 0, 0, 1])
    back = Matrix([1, 0, 0, -1])
    light = (null * null.T + back * back.T) / 2
    # Trace reversal at 00 has coefficient +g/2 because g00 is -1.
    lapse = diag(1, 0, 0, 0) + METRIC / 2
    targets = Matrix([packed(v) for v in (lapse, light, light - 2 * lapse)])
    solution, params = table.T.gauss_jordan_solve(targets.T)
    assert params.rows == 0
    weights = solution.T
    assert weights * table == targets
    witness = diag(-1, *[Rational(5, 3)] * 3)
    readings = (U * witness * U.T).diagonal().T
    errors = Matrix([sum(abs(e) for e in row) for row in weights.tolist()])
    out = weights * readings
    assert errors == out.applyfunc(abs)
    essential = []
    for i in range(U.rows):
        subset = table.copy()
        subset.row_del(i)
        essential.append(subset.col_join(targets).rank() > subset.rank())
    assert all(essential)
    return {
        "scope": "Exact algebra on arbitrary symmetric forms. No simulated observations.",
        "frames_txyz": [[str(v) for v in row] for row in U.tolist()],
        "symmetric_entries": len(PAIRS),
        "design_rank": table.rank(),
        "deleting_frame_loses_joint_decoder": essential,
        "quantities": ["lapse", "two_way_optical", "two_way_optical_minus_twice_lapse"],
        "weights": [[str(v) for v in row] for row in weights.tolist()],
        "sharp_error_factors": list(map(str, errors)),
        "witness_diagonal": list(map(str, witness.diagonal())),
        "witness_readings": list(map(str, readings)),
        "witness_outputs": list(map(str, out)),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    verify = parser.parse_args().verify
    data = json.dumps(run(), indent=2) + "\n"
    if verify:
        if data != (HERE / "readings.json").read_text():
            raise SystemExit("six-frame receipt differs")
        print("Verified the six-frame receipt.")
    else:
        print(data, end="")
