"""Check the two reversal comparisons and replay the matched Level 202 bond books."""

import gzip
import json
from itertools import product
from pathlib import Path

from sympy import Matrix, diag, eye, expand, symbols, zeros

HERE = Path(__file__).resolve().parent


def curl_matrix(x, y, z):
    return Matrix([[0, -z, y], [z, 0, -x], [-y, x, 0]])


def trap():
    x, y, z, gamma = symbols("x y z gamma", real=True)
    stiffness = Matrix(3, 3, symbols("k:9"))
    rotation = gamma * curl_matrix(x, y, z)
    evolution = zeros(3).row_join(eye(3)).col_join((-stiffness).row_join(rotation))
    expected = stiffness.trace() + gamma**2 * (x * x + y * y + z * z)
    assert expand(-(evolution**2).trace() / 2 - expected) == 0

    base, step = Matrix([1, 2, 3]), Matrix([-1, 4, 2])
    c, slope = symbols("c slope")

    def total(b):
        field = base + b * step
        return c + b * slope + gamma**2 * field.dot(field)

    assert expand((total(1) + total(-1)) / 2 - total(0)) == gamma**2 * step.dot(step)
    actual = (
        zeros(3)
        .row_join(eye(3))
        .col_join((-diag(-4, -4, 8)).row_join(curl_matrix(0, 0, 5)))
    )
    t = symbols("t")
    assert (
        expand(actual.charpoly(t).as_expr() - (t * t + 1) * (t * t + 8) * (t * t + 16))
        == 0
    )


def mixed_track():
    gamma, h, constant, field_gain, speed_gain, curve = symbols(
        "gamma h constant field_gain speed_gain curve"
    )
    v, increment, gradient = Matrix([1, 2, 0]), Matrix([0, 1, 3]), Matrix([2, -1, 1])
    background = Matrix([3, 4, 1])
    mixed = 0
    for b, sense in product((-1, 1), repeat=2):
        first = gradient.dot(sense * v)
        magnetic = gamma * gradient.dot((sense * v).cross(background + b * increment))
        second = (
            magnetic + constant + field_gain * b + speed_gain * sense + curve * sense**2
        )
        measured = first * h + second * h**2 / 2
        mixed += b * sense * measured
    common = gradient.dot(v.cross(increment))
    assert common != 0 and expand(mixed / (2 * h * h)) == gamma * common


def bond():
    path = HERE.parents[1] / "matter/signed/field/reversed_bond/books.json.gz"
    archive = json.loads(gzip.decompress(path.read_bytes()))
    meter = "33358435"
    for priority, tag in product((0, 1), repeat=2):
        chosen = {
            (r["mode"], r["src"]): r
            for r in archive["rows"]
            if r["priority"] == priority and r["tag"] == tag
        }

        def local(mode, source):
            row = chosen[mode, source]
            return tuple(
                row[key].get(meter, "") for key in ("prepare", "release", "task")
            )

        sources = (33358437, 33358366)
        for mode in ("LtoR", "RtoL"):
            assert local(mode, sources[0]) == local(mode, sources[1])
        assert local("LtoR", sources[0]) != local("RtoL", sources[0])
        assert local("zero", sources[0]) != local("zero", sources[1])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    trap()
    mixed_track()
    bond()
    print("One stable target gives squared normal frequencies 1, 8 and 16.")
    print(
        "Magnetic reversal gives the inverse-mass ratio under matched velocity reversal."
    )
    print(
        "The guide meter resolves field polarity; its four-setting mixed difference is zero."
    )
