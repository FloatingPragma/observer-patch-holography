"""Exact optical frame controls. No native optical metric is inferred."""

import argparse
from itertools import combinations_with_replacement
import json
from pathlib import Path

import sympy as s


HERE = Path(__file__).resolve().parent
PAIRS = tuple(combinations_with_replacement(range(4), 2))
T = s.Matrix([1, 0, 0, 0])
SPATIAL = tuple(s.eye(4)[:, i] for i in range(1, 4))
AXIAL = tuple(T + sign * u for u in SPATIAL for sign in (-1, 1))
DIAGONAL = tuple(T + s.Rational(3, 5) * u + s.Rational(4, 5) * v
                 for i, u in enumerate(SPATIAL) for v in SPATIAL[i+1:])
HELD = s.Matrix([1, s.Rational(1, 3), s.Rational(2, 3), s.Rational(2, 3)])
MISMATCH = s.Matrix([1, s.Rational(1, 3), s.Rational(2, 3), s.Rational(3, 4)])
FLAT = s.diag(-1, 1, 1, 1)


def require(test, message):
    if not test:
        raise ValueError(message)


def row(v):
    """Coefficients on the ten symmetric entries of g in the reporting chart."""
    return [v[i] * v[j] * (1 if i == j else 2) for i, j in PAIRS]


def matrix(vals):
    g = s.zeros(4)
    for (i, j), x in zip(PAIRS, vals, strict=True):
        g[i, j] = g[j, i] = x
    return g


def metric(clock, rays):
    design = s.Matrix([row(v) for v in rays] + [row(clock)])
    require(design.shape == (10, 10) and design.det() != 0, "Metric not identified")
    inv = design.inv()
    g = matrix(inv * s.Matrix([0] * 9 + [-1]))
    return g, inv


def q(g, v):
    return (v.T * g * v)[0]


def density(g):
    return s.sqrt(-g.det())


def log_vector(v):
    return [str(x) for x in v]


def report():
    first = s.Matrix([row(v) for v in AXIAL] + [row(T)])
    require(first.rank() == 7, "Expected unresolved three spatial shears")
    alternative = FLAT.copy()
    alternative[1, 2] = alternative[2, 1] = s.Rational(3, 5)
    require(alternative[1:, 1:].is_positive_definite, "Not Lorentzian")
    require(q(alternative, T) == -1 and all(q(alternative, v) == 0 for v in AXIAL),
            "Shear changes previously booked records")
    require(density(alternative) == s.Rational(4, 5), "Unexpected shear density")
    require(q(alternative, DIAGONAL[0]) == s.Rational(72, 125),
            "Held mixed direction does not distinguish the two choices")

    solved, inv = metric(T, AXIAL + DIAGONAL)
    require(solved == FLAT and q(solved, HELD) == 0, "Held read in first chart disagrees")

    # Make the second description an observer chart with deliberately
    # different clock-coordinate and space-coordinate conventions.
    actual = s.Matrix([[2, 1, 0, 0], [0, 3, 0, 0], [0, 0, 1, 1], [0, 0, 0, 1]])
    into_second = actual.inv()
    secondary, _ = metric(into_second * T, tuple(into_second * v for v in AXIAL + DIAGONAL))
    shared = s.Matrix.hstack(T, AXIAL[1], AXIAL[3], AXIAL[5])
    shared_second = into_second * shared
    # Fit the overlap transition to four paired displacement reports,
    # without using metric coefficients or the held displacement.
    j = shared * shared_second.inv()
    require(j * (into_second * HELD) == HELD, "Held chart transition fails")
    require(secondary == j.T * solved * j, "Reports fail overlap covariance")
    require(q(secondary, into_second * HELD) == 0, "Held read in second chart disagrees")
    require(density(secondary) / abs(j.det()) == density(solved), "Different invariant measure")

    # Not an experimental error model. This assumes independent bounds
    # for *design coefficients* and an exact booked clock normalization.
    entry_width = s.Rational(1, 2000)
    matrix_width = 10 * entry_width
    norm_infty = max(sum(abs(x) for x in line) for line in inv.tolist())
    contraction = norm_infty * matrix_width
    require(contraction < 1, "Precision does not protect matrix rank")
    coefficient_width = contraction / (1 - contraction)
    eigen_error = 4 * coefficient_width
    require(eigen_error < 1, "Precision does not protect Lorentz signature")
    mismatch = abs(q(solved, MISMATCH))
    mismatch_width = sum(abs(x) for x in row(MISMATCH)) * coefficient_width
    require(mismatch > mismatch_width, "Withheld perturbed direction is unresolved")

    return {
        "scope": "Supplied affine Lorentz control; rays and clock coordinates are not native readings.",
        "fit_rays": [log_vector(v) for v in AXIAL + DIAGONAL],
        "proper_clock_tangent": log_vector(T),
        "rank_with_six_axial_and_clock": first.rank(),
        "unresolved_alternative_g12": "3/5",
        "alternative_to_flat_density_ratio_in_same_chart": str(density(alternative)),
        "first_added_diagonal_quadratic_under_alternative": str(q(alternative, DIAGONAL[0])),
        "held_tenth_ray": log_vector(HELD),
        "held_tenth_quadratic_both_charts": "0",
        "overlap_first_frame_column_matrix": [log_vector(line) for line in shared.tolist()],
        "overlap_second_frame_column_matrix": [log_vector(line) for line in shared_second.tolist()],
        "solved_first_metric": [log_vector(line) for line in solved.tolist()],
        "solved_second_metric": [log_vector(line) for line in secondary.tolist()],
        "overlap_jacobian_determinant_abs": str(abs(j.det())),
        "second_coordinate_density": str(density(secondary)),
        "second_coordinate_volume_of_same_cell": str(1 / abs(j.det())),
        "two_chart_invariant_4_measure_of_same_cell": str(density(solved)),
        "example_precision": {
            "max_entry_error_in_design": str(entry_width),
            "design_inverse_norm_infty": str(norm_infty),
            "upper_bound_metric_coefficient_error": str(coefficient_width),
            "upper_bound_eigenvalue_error": str(eigen_error),
            "local_four_density_enclosure_in_chart": [
                str((1 - eigen_error)**2), str((1 + eigen_error)**2)
            ],
            "bound_on_mismatch_quadratic_error": str(mismatch_width),
            "mismatch_direction": log_vector(MISMATCH),
            "nominal_mismatch_abs_quadratic": str(mismatch),
        },
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--verify", action="store_true")
    args = p.parse_args()
    result = json.dumps(report(), indent=2) + "\n"
    f = HERE / "null-frame.json"
    if args.verify:
        require(f.read_text() == result, "Different null-frame receipt")
        print("Verified rank, held ray and observer-chart invariant control")
    else:
        print(result, end="")


if __name__ == "__main__":
    main()
