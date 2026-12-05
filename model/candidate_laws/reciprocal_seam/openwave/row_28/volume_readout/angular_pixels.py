"""Bounded check of equal proper pixels on the native spherical direction map."""

from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from math import acos, atan2, isclose, pi, sqrt
from pathlib import Path

from model.candidate_laws.mamenas_visser.openwave.gravity_geometry.row28_level.level202_gateway import (
    check,
)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def golden_dot(left, right):
    """Dot product of literal vectors as a + b*phi, using phi^2 = phi + 1."""
    a, b = 0, 0
    for x, y in zip(left, right, strict=True):
        term, sign = abs(x * y), (1 if x * y > 0 else -1)
        if term in (1, 4):
            a += sign
        if term in (2, 4):
            b += sign
    return a, b


def exact_strict_inequality():
    """Middle excess > pi/20. All comparisons here are rational."""
    # sin(pi/5)^2 = (5 - sqrt(5))/8 < (3/5)^2.
    # The latter inequality is equivalent to sqrt(5) > 53/25.
    lower = 5 - 8 * Fraction(3, 5) ** 2
    require(lower == Fraction(53, 25) and 0 < lower and lower**2 < 5,
            "Could not separate sin(pi/5) from 3/5")
    # cos(7*pi/20)^2 = (1 - sin(pi/5))/2 > 1/5.
    # Thus acos(1/sqrt(5)) > 7*pi/20 and 3*acos(1/sqrt(5))-pi > pi/20.
    require((1 - Fraction(3, 5)) / 2 == Fraction(1, 5), "Bad cosine threshold")


def midpoint(interval):
    return (interval[0] + interval[1]) / (2 * check.S)


def solid_angle(triangle):
    """Independent numerical display check using the solid-angle determinant."""
    a, b, c = triangle
    numerator = midpoint(check.dot(a, check.cross(b, c)))
    denominator = 1 + sum(midpoint(check.dot(u, v)) for u, v in combinations(triangle, 2))
    require(numerator > 0 and denominator > 0, "Unexpected orientation or triangle size")
    return 2 * atan2(numerator, denominator)


def audit():
    exact_strict_inequality()
    inputs = check.HERE / "inputs.json"
    data = json.loads(inputs.read_text())
    check.verify_inputs(data)
    sphere = check.Sphere(data)
    vertices = data["geometric_literals"]["BASE_VERTICES"]
    require(len(vertices) == 12 and len(sphere.faces) == 20, "Unexpected root triangulation")
    require(all(sorted(map(abs, v)) == [0, 1, 2] for v in vertices), "Not golden vertices")
    for face in sphere.faces:
        for i, j in combinations(face, 2):
            require(golden_dot(vertices[i], vertices[j]) == (0, 1), "Not a regular root face")

    # 3*acos(1/sqrt(5))-pi follows from the spherical cosine rule applied
    # to the great-circle triangle joining the three normalized midpoints.
    parent = pi / 5
    equal_share = parent / 4
    middle = 3 * acos(1 / sqrt(5)) - pi
    corner = (parent - middle) / 3
    for root in range(20):
        require(isclose(solid_angle(sphere.triangle(0, root)), parent, abs_tol=1e-14, rel_tol=0),
                "Native root angular area did not match")
        for child in range(4):
            observed = solid_angle(sphere.triangle(1, 4 * root + child))
            expected = middle if child == 3 else corner
            require(isclose(observed, expected, abs_tol=1e-14, rel_tol=0),
                    "Native child's angular area did not match")

    levels = {}
    for level in (1, 13, 202):
        descendants = 4 ** (level - 1)
        share = Fraction(descendants, 20 * 4**level)
        require(share == Fraction(1, 80), "Address census is not refining fourfold")
        levels[str(level)] = {"descendants_per_level_1_child": str(descendants),
                              "whole_screen_address_share": str(share)}

    return {
        "scope": "Native angular tower only. No electric records, proper-area or clock readout.",
        "verified_root_faces": 20,
        "verified_level_1_children": 80,
        "middle_solid_angle_sr": middle,
        "corner_solid_angle_sr": corner,
        "equal_pixel_solid_angle_sr": equal_share,
        "middle_over_equal_pixel": middle / equal_share,
        "corner_over_equal_pixel": corner / equal_share,
        "exact_sign": "middle > pi/20 > corner",
        "level_controls": levels,
        "source_sha256": {p.name: sha256(p.read_bytes()).hexdigest()
                          for p in (Path(check.__file__), inputs)},
    }


if __name__ == "__main__":
    print(json.dumps(audit(), indent=2))
