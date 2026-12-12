"""Certify leakage for all matched combinations from three short time differences."""

from hashlib import sha256
import json

import sympy as sp

from . import read


def positive(matrix, margin):
    assert matrix.is_symmetric()
    shifted = matrix - margin * sp.eye(matrix.rows)
    minors = [shifted[:i, :i].det() for i in range(1, matrix.rows + 1)]
    assert min(minors) > 0
    return [str(x) for x in minors]


def block(a, b, c):
    return a.row_join(b).col_join(b.row_join(a + c))


def record():
    raw = read.FILE.read_bytes()
    panel = json.loads(raw)
    y = [sp.Matrix(m).applyfunc(sp.Rational) for m in panel["signed_sums"]]
    a, b, c = [p - q for p, q in zip(y, y[1:])]
    # For each entry of Y allow ±1/4000, retaining reciprocity of true means.
    error = sp.Rational(1, 4000)
    assert 6 * 4 * error < sp.Rational(7, 1000)
    assert 3 * 6 * error < sp.Rational(1, 2)
    outside = c + a - b * a.inv() * b
    return dict(
        release=panel["release"],
        manifests=panel["manifests"],
        ports_sha256=panel["ports_sha256"],
        signed_sums_sha256=sha256(raw).hexdigest(),
        error_per_entry=str(error),
        minors_for_half=dict(
            first=positive(a, sp.S.Half),
            above_one=positive(b - a, sp.S.Half),
            below_two=positive(2 * a - b, sp.S.Half),
        ),
        block_minors_for_seven_thousandths=positive(
            block(a, b, c), sp.Rational(7, 1000)
        ),
        residual_minors=positive(outside, 0),
        volume_measured=str(c.det() / a.det()),
        volume_invariant=str((c - outside).det() / a.det()),
    )


if __name__ == "__main__":
    print(json.dumps(record(), indent=2))
