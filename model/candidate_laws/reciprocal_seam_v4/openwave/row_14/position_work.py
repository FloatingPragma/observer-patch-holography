"""Correlate the local centre charge and a separate middle displacement on N."""

import json
from pathlib import Path

import sympy as s

OUT = Path(__file__).with_suffix(".json")
BASE = OUT.parent.parent / "row_13"
SCALE = 10**12
CUT = s.Rational(131, 1000)
DELTA = s.Rational(7, 100)


def form(readings):
    """Four inputs are line 0, line 1 and equal sums with relative 1 or i."""
    a, b, x, y = readings
    h = s.Rational(a + b, 2)
    off = x - h - s.I * (y - h)
    return s.Matrix([[a, off], [s.conjugate(off), b]]) / SCALE


def sym(a, b):
    return (s.kronecker_product(a, b) + s.kronecker_product(b, a)) / 2


def witness(f, c, g, d):
    # Evaluate on two independent draws from the SAME launch distribution.
    return 4 * (sym(f, d) - sym(c, g)) / 3 - DELTA * sym(f, g)


def minors(matrix):
    return [s.cancel(matrix[:k, :k].det()) for k in range(1, matrix.rows + 1)]


def certify(matrix, floor):
    ds = minors(matrix - floor * s.eye(matrix.rows))
    if not all(x > 0 for x in ds):
        raise ValueError("Strict margin fails")
    return [str(x) for x in ds]


def report():
    data = json.loads((BASE / "gap_gradient.json").read_bytes())
    assert data["scale"] == SCALE
    stroke = next(
        x for x in data["N"]["strokes"] if (x["spread"], x["shift"]) == (10, 9)
    )
    branches = []
    forms = []
    for j, sign in [(0, 1), (2, -1)]:
        rec = stroke["minority"][j]
        f, c = map(form, (rec["frequency"], rec["weak_centre"]))
        forms.extend((f, c))
        certify(f, s.Rational(200 if j == 0 else 44, 10**6))
        certify((426 if j == 0 else 523) * s.eye(2) / 100000 - f, 0)
        certify((36 if j == 0 else 127) * s.eye(2) / 100000 - c, 0)
        certify(c, 0)
        certify(f - c, 0)
        margin = sign * ((f - 4 * c) / 3 - CUT * f)
        certify(margin, s.Rational(5 if j == 0 else 2, 10**7))
        branches.append(
            dict(
                minority=j + 1,
                shift_units=rec["stroke_units"][1],
                joint=rec["frequency"],
                weak_centre=rec["weak_centre"],
                centre_over_e=[
                    round((a - 4 * b) / (3 * a), 9)
                    for a, b in zip(rec["frequency"], rec["weak_centre"], strict=True)
                ],
            )
        )
    proof = certify(witness(*forms), s.Rational(2, 10**9))
    return dict(
        manifest=data["manifest"],
        centre=data["holders"][450 - 424],
        stop=12,
        inventory="N",
        scale=SCALE,
        branches=branches,
        charge_cut=str(CUT),
        matched_difference_above=str(DELTA),
        margin_subtracted="2/1000000000",
        leading_minors=proof,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
