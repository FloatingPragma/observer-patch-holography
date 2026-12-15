"""Recover ten local Einstein components from signed diamond-volume coefficients."""

from itertools import combinations_with_replacement
import json
from pathlib import Path

from sympy import Matrix, Rational as Q, diag, eye

OUT = Path(__file__).with_suffix(".json")
ENTRIES = list(combinations_with_replacement(range(4), 2))
METRIC = diag(-1, 1, 1, 1)
AXES = [eye(3).row(i) for i in range(3)]
FRAMES = (
    [[1, 0, 0, 0]]
    + [[Q(5, 3), *(s * Q(4, 3) * v)] for v in AXES for s in (1, -1)]
    + [[3, *(2 * (a + b))] for i, a in enumerate(AXES) for b in AXES[i + 1 :]]
)
REVERSE = [3, -2, -2, 0]


def design(frames):
    return Matrix(
        [[u[i] * u[j] * (1 if i == j else 2) for i, j in ENTRIES] for u in frames]
    )


def pack(tensor):
    return Matrix([tensor[i, j] for i, j in ENTRIES])


def decode(values):
    h = design(FRAMES).inv() * Matrix(values)
    return 30 * h - 12 * pack(METRIC).dot(h) * pack(METRIC)


def coefficient(full, half, tau):
    """Inputs are derivatives of log counts at the two proper durations."""
    return 4 * (full - half) / (3 * tau**2)


def report():
    inverse = design(FRAMES).inv()
    g = pack(METRIC)
    linear = (30 * eye(10) - 12 * g * g.T) * inverse
    held = design([REVERSE]) * inverse
    radiation = diag(1, Q(1, 3), Q(1, 3), Q(1, 3)) / 16
    expected = design(FRAMES) * pack(radiation) / 30
    return dict(
        domain="Local tetrad coefficients only. No measured volumes.",
        vectors=[list(map(str, u)) for u in FRAMES],
        packed_components=[str(i) + str(j) for i, j in ENTRIES],
        component_error_factors=[
            str(sum(abs(v) for v in linear.row(i))) for i in range(10)
        ],
        radiation_per_coupling=list(map(str, expected)),
        held_frame=REVERSE,
        held_weights=list(map(str, held)),
        held_residual_factor=str(sum(map(abs, held)) + 1),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
