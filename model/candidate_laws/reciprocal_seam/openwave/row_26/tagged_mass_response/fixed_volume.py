"""Finite clock-preserving geometric alternatives and the missing proper-ball reading."""

import argparse
from fractions import Fraction as Q
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
SIGN = (-1, 1, 1, 1)


def curvature(alpha):
    # At the centre of g=(1+alpha*r²)^2 eta the first metric derivatives vanish.
    # metric_second(i,j,k,n) is the second partial derivative d_k d_n g_ij at the observer.
    def metric_second(i, j, k, n):
        return 4 * alpha * SIGN[i] if i == j and k == n and k else Q(0)

    def ricci(i, j):
        return (
            sum(
                SIGN[a]
                * (
                    metric_second(a, j, a, i)
                    + metric_second(a, i, a, j)
                    - metric_second(i, j, a, a)
                    - metric_second(a, a, i, j)
                )
                for a in range(4)
            )
            / 2
        )

    scalar = sum(SIGN[i] * ricci(i, i) for i in range(4))
    tensor = [
        [ricci(i, j) - (SIGN[i] * scalar / 2 if i == j else 0) for j in range(4)]
        for i in range(4)
    ]
    assert tensor[0][0] == -12 * alpha and scalar == -36 * alpha
    return dict(central_einstein_uu=str(tensor[0][0]), ricci_scalar=str(scalar))


def fixed_volume(alpha, radius):
    # Divide V by 4*pi. On this planted local metric the volume is a polynomial.
    def volume(r):
        return (
            r**3 / 3
            + 3 * alpha * r**5 / 5
            + 3 * alpha**2 * r**7 / 7
            + alpha**3 * r**9 / 9
        )

    def area_ratio(r):
        return r**2 * (1 + alpha * r**2) ** 2 / radius**2

    target = radius**3 / 3
    lo, hi = Q(0), 2 * radius
    assert volume(lo) < target < volume(hi) and 1 + 3 * alpha * hi**2 > 0
    for _ in range(70):
        mid = (lo + hi) / 2
        if volume(mid) <= target:
            lo = mid
        else:
            hi = mid
    assert volume(lo) <= target <= volume(hi)
    # Give outward rational bounds at the printed resolution.
    scale = 10**12

    def interval(a, b):
        return [str(Q(a * scale // 1, scale)), str(Q(-(-b * scale // 1), scale))]

    return dict(
        coordinate_radius_over_control=interval(lo / radius, hi / radius),
        area_over_control=interval(area_ratio(lo), area_ratio(hi)),
        relative_area_approx=round(float((area_ratio(lo) + area_ratio(hi)) / 2), 10),
    )


def run():
    radius = Q(1, 4)
    rprime = -3 * radius**3 / 5
    # Both sides below are divided by 4*pi; at zero contrast dr/dalpha
    # follows by differentiating the independently integrated proper volume.
    assert radius**2 * rprime + 3 * radius**5 / 5 == 0
    area_derivative = 2 * radius * rprime + 2 * radius**4
    assert (
        area_derivative == -(radius**4) * Q(curvature(Q(1))["central_einstein_uu"]) / 15
    )
    return dict(
        comparison_ball_volume_radius=str(radius),
        example_units="arbitrary common chart length",
        area_derivative_over_4pi=str(area_derivative),
        arms={
            str(a): dict(**curvature(a), **fixed_volume(a, radius))
            for a in (Q(-1, 16), Q(0), Q(1, 16))
        },
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    arg = cli.parse_args()
    content = json.dumps(run(), indent=2) + "\n"
    target = HERE / "fixed-volume.json"
    if arg.verify:
        assert target.read_text() == content
    else:
        target.write_text(content)
    print(
        "Verified three smooth clock-preserving controls, curvature and fixed-volume area."
    )
