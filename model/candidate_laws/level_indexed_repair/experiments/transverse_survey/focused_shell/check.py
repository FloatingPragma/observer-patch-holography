"""Exact-volume tests for radially focused area bounds. All public values are in units of 4π."""

import argparse
from fractions import Fraction as Q
from itertools import product
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import shells  # noqa: E402


def brackets(volumes, radius, h, error):
    """Bound the true area given reported V(R-h), V(R), V(R+h) with error."""
    left, centre, right = volumes
    inside = (radius**3 - (radius - h) ** 3) / (3 * radius**2)
    outside = ((radius + h) ** 3 - radius**3) / (3 * radius**2)
    assert 0 < h < radius and inside > 0 and outside > 0
    assert inside == h * (1 - h / radius + (h / radius) ** 2 / 3)
    assert outside == h * (1 + h / radius + (h / radius) ** 2 / 3)
    return (right - centre - 2 * error) / outside, (centre - left + 2 * error) / inside


def comparison(name, volume, area, radius, h, error, focused=True):
    vols = tuple(volume(r) for r in (radius - h, radius, radius + h))
    exact = brackets(vols, radius, h, Q(0))
    central = brackets(vols, radius, h, error)
    # Endpoints depend affinely on the three reported volumes. Their extrema
    # over every permitted measurement error are attained at these vertices.
    possible = [
        brackets(
            tuple(v + s * error for v, s in zip(vols, signs, strict=True)),
            radius,
            h,
            error,
        )
        for signs in product((-1, 1), repeat=3)
    ]
    worst = min(p[0] for p in possible), max(p[1] for p in possible)
    a = area(radius)
    if focused:
        assert exact[0] <= a <= exact[1]
        assert all(lo <= a <= hi for lo, hi in possible)
    else:
        assert all(lo > a > hi for lo, hi in possible)
    return dict(
        name=name,
        area=a,
        volumes=vols,
        exactBounds=exact,
        ifReportedAtTrueVolumes=central,
        acrossAllReports=worst,
    )


def original_profile(sign, r, h, error):
    # Independent formula for the primitive; frozen checker verifies the
    # polynomial Bernstein certificates for f >= 0 and concavity.
    a = Q(sign, 128)

    def volume(x):
        return x**3 / 3 - x**5 / 20 + a * x**5 * (1 - x**2) * (1 - 4 * x**2) / 6

    def area(x):
        return x**2 - x**4 / 4 + a * (5 * x**4 - 35 * x**6 + 36 * x**8) / 6

    assert volume(Q(1, 2)) == Q(77, 1920) and volume(r) == Q(17, 60)
    assert area(r) == Q(3, 4) + a
    inner_slope, outer_slope = shells.profile(sign, h)
    assert volume(r) - volume(r - h) == h * inner_slope
    assert volume(r + h) - volume(r) == h * outer_slope
    return comparison("low" if sign < 0 else "high", volume, area, r, h, error)


def cubic_control(sign, r, h, error):
    # f=x(1±x²/2), regular at the centre and positive for this full survey.
    def volume(x):
        return x**3 / 3 + sign * x**5 / 5 + x**7 / 28

    def area(x):
        return (x + sign * x**3 / 2) ** 2

    assert (r + h) ** 2 < 2
    assert 1 - Q(3, 2) * (r - h) ** 2 < 0  # contracting case has f' < 0 across shell
    doc = comparison(
        "contracting" if sign < 0 else "defocusing",
        volume,
        area,
        r,
        h,
        error,
        focused=sign < 0,
    )
    left, centre, right = doc["volumes"]
    old = (centre - left) / h, (right - centre) / h
    if sign < 0:
        assert old[0] > area(r) > old[1]
    else:
        assert old[0] < area(r) < old[1]
    doc["ifIncreasingAreaWereAssumed"] = old
    return doc


def compute():
    radius, h, error = Q(1), Q(1, 256), Q(1, 2**18)
    low, high = [original_profile(s, radius, h, error) for s in (-1, 1)]
    thresholds = {}
    for name in ("exactBounds", "ifReportedAtTrueVolumes", "acrossAllReports"):
        low_bounds, high_bounds = low[name], high[name]
        c = 2 * (high_bounds[0] - low_bounds[1]), 2 * (high_bounds[1] - low_bounds[0])
        assert 0 < c[0] <= Q(1, 32) <= c[1]
        thresholds[name] = c
    # Per-volume absolute error where the lower endpoint for a high arm and
    # upper endpoint for a low arm meet for the most adverse allowed reports.
    gap = high["exactBounds"][0] - low["exactBounds"][1]
    outer = h * (1 + h + h * h / 3)
    inner = h * (1 - h + h * h / 3)
    limit = gap / (4 / outer + 4 / inner)
    assert error < limit
    return dict(
        radius=radius,
        halfThickness=h,
        perVolumeError=error,
        focusedControls=[low, high],
        positiveFourAreaContrast=thresholds,
        worstCaseCriticalError=limit,
        contracting=cubic_control(-1, radius, h, error),
        defocusing=cubic_control(1, radius, h, error),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Verification needs assertions")
    values = compute()
    raw = json.dumps(values, default=str, indent=2) + "\n"
    path = HERE / "results.json"
    if args.record:
        path.write_text(raw)
    else:
        assert path.read_text() == raw
    for item in values["focusedControls"] + [
        values["contracting"],
        values["defocusing"],
    ]:
        print(
            item["name"],
            "area",
            item["area"],
            "focused inequalities on exact volumes",
            *(float(v) for v in item["exactBounds"]),
        )
    print(
        "Four-area contrast across all admitted reports",
        *(float(v) for v in values["positiveFourAreaContrast"]["acrossAllReports"]),
    )
    print(
        "Per-volume worst-case disjointness needs error below",
        float(values["worstCaseCriticalError"]),
    )
