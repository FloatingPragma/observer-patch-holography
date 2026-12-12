"""Replay the small material survey and distinguish area-only controls."""

from fractions import Fraction as F
from hashlib import sha256
import json
from math import factorial, prod
from pathlib import Path

import numpy as np
import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_27 import (
    bundle_aperture as survey,
)

from model.candidate_laws.reciprocal_seam.openwave.row_28.operational_endpoint import (
    read as loop,
)

HERE = Path(__file__).resolve().parent


def area_squared(sides):
    sides = list(map(F, sides))
    p = sum(sides) / 2
    assert p > max(sides)
    return p * prod(p - x for x in sides)


def comparisons():
    paths = [
        survey.HERE / "material-ray-readings.npz",
        survey.HERE.parent / "row_26/boundary-survey-records.npz",
    ]
    with np.load(paths[0], allow_pickle=False) as rays, np.load(
        paths[1], allow_pickle=False
    ) as marks:
        report = survey.angular_census(rays, marks)
    assert report == json.loads(survey.OUTPUT.read_bytes())
    groups = report["material"]
    trials = []
    for row in groups["matched_triangle_records"]:
        initial = row["sender_half_return_durations_in_sorted_pair_order"]
        final = row["receiver_half_return_durations"]
        trials.append(
            dict(
                from_owners=row["emitters"],
                to_owners=row["receivers"],
                sender_sides=initial,
                receiver_sides=final,
                squared_area_ratio=str(area_squared(final) / area_squared(initial)),
            )
        )
    return dict(
        law=report["law"],
        owners=report["observers"],
        hashes={p.name: sha256(p.read_bytes()).hexdigest() for p in paths},
        matched_independent_rays=groups["matched_independent_rays"],
        clocked_receivers=groups["receivers_with_own_booked_terminal_hand"],
        optical_triangles=trials,
    )


def product_bounds(s):
    # cosh(s) cos(s) = sum (-4)^j s^(4j)/(4j)! by taking
    # the real part of cosh((1+i)s). Alternating for |s| <= 1.
    if not 0 <= s <= 1:
        raise ValueError("Need a sine between 0 and 1")
    terms = [(-4) ** j * F(s) ** (4 * j) / factorial(4 * j) for j in range(5)]
    return sum(terms[:4]), sum(terms)


def controls():
    lower, upper = product_bounds(F(4, 5))
    assert F(931, 1000) < lower <= upper < F(933, 1000)
    return dict(
        flat_free_shear=[str((1 + t) * (1 - t / 2)) for t in (F(0), F(1, 2), F(1))],
        product_oblique_area_ratio_bounds=[str(lower), str(upper)],
    )


def skew(left, right):
    """Coefficients of skew(Yᵀ H Y_next) on H11, H12 and H22."""
    basis = sp.diag(1, 0), sp.Matrix([[0, 1], [1, 0]]), sp.diag(0, 1)
    return [(left.T * h * right - right.T * h * left)[0, 1] for h in basis]


def returns():
    measured = loop.local()
    raw = json.loads((loop.survey.HERE / "readings.json").read_bytes())
    samples = raw["records"]["signed_circulations_in_billionths"]
    order = raw["records"]["order"]
    traces = [list(map(sp.Rational, r["returns"])) for r in measured["records"]]
    matrices = []
    for n, (right, plus, minus) in enumerate(zip(*traces, strict=True)):
        cross = (plus - minus) / 4
        Y = sp.Matrix([[(plus + minus) / 2 - right, cross], [cross, right]])
        for k, choice in enumerate(([1, 0], [0, 1])):
            assert [round(F(a) * 3 * 10**9) for a in Y[:, k]] == samples[n][
                order.index(choice)
            ]
        matrices.append(Y)
    rows = sp.Matrix([skew(matrices[i], matrices[i + 1]) for i in range(3)])
    assert max(abs(a) for m in matrices[:4] for a in m) <= 7
    assert max(abs(x) for x in rows) <= 2
    eps = F(1, 10**6)
    drift = 4 * (14 * eps + eps**2)
    error = 6 * ((2 + drift) ** 3 - 8)
    det = F(rows.det())
    assert det > error
    return dict(
        release=raw["release"],
        manifests=measured["manifests"],
        normalized_matrices=[
            [[str(x) for x in row] for row in m.tolist()] for m in matrices[:4]
        ],
        first_determinants=[str(m.det()) for m in matrices[:4]],
        skew_determinant=str(det),
        per_entry_error=str(eps),
        determinant_error_ceiling_millionths=int(error * 10**6) + 1,
    )


def run():
    return dict(
        replay=comparisons(), electric=returns(), constructed_controls=controls()
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(json.dumps(run(), indent=2))
