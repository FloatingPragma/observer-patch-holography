"""Recover effective radial shell weights and the exact uniform tolerance criterion."""

import json
from collections import Counter
from itertools import combinations, pairwise
from math import isclose, pi, sin

from .compare import HERE, RADII


def transform(radii, curvature):
    """F(x)=Y, weight b such that Y=b*s. curvature is reciprocal dS radius."""
    if not radii or radii[0] <= 0 or any(x >= y for x, y in pairwise(radii)):
        raise ValueError("increasing positive proper radii required")
    if curvature < 0 or curvature * radii[-1] > pi / 2:
        raise ValueError("outside the common static patch")
    if not curvature:
        return [0.0] + [r * r for r in radii], [0.0] + [r / pi for r in radii]
    # x=2(1-cos(kR))/k². This normalization has a continuous flat limit.
    return (
        [0.0] + [(2 * sin(curvature * r / 2) / curvature) ** 2 for r in radii],
        [0.0] + [sin(curvature * r) / (pi * curvature) for r in radii],
    )


def interpolate(x, f, j, i, k):
    return ((x[k] - x[i]) * f[j] + (x[i] - x[j]) * f[k]) / (x[k] - x[j])


def fit(radii, profile, curvature=0.0):
    """A finite cone membership test with optimal simultaneous absolute error."""
    x, b = transform(radii, curvature)
    n = len(x)
    y = [0.0] + [a * z for a, z in zip(b[1:], profile, strict=True)]
    floor = max(0.0, -min(profile))
    for j, i, k in combinations(range(n), 3):
        e = (y[i] - interpolate(x, y, j, i, k)) / (b[i] + interpolate(x, b, j, i, k))
        floor = max(floor, e)
    hi = [max(0.0, v + floor * t) for v, t in zip(y, b, strict=True)]
    hull = [
        min(
            [hi[i]]
            + [interpolate(x, hi, j, i, k) for j in range(i) for k in range(i + 1, n)]
        )
        for i in range(n)
    ]
    slopes = [(hull[i + 1] - hull[i]) / (x[i + 1] - x[i]) for i in range(n - 1)]
    masses = [v - u for u, v in pairwise([0.0, *slopes])]
    projected = [
        sum(m * max(0.0, x[i] - x[j]) for j, m in enumerate(masses)) / b[i]
        for i in range(1, n)
    ]
    assert min(masses) >= -1e-11
    assert isclose(
        max(abs(z - f) for z, f in zip(profile, projected, strict=True)),
        floor,
        rel_tol=1e-10,
        abs_tol=1e-11,
    )
    return floor, projected, masses


def audit():
    data = json.loads((HERE / "records.json").read_text())
    readings = data["signatures"]
    radii = list(map(float, RADII))
    groups = Counter((scheme, d, *cols) for scheme, _i, _j, d, *cols in data["pairs"])
    rows = []
    for (scheme, d, *cols), n in sorted(groups.items()):
        s = [readings[k]["slope"] for k in cols]
        # The endpoint or sign obstruction suffices for the uniform minimum.
        # Some profiles have larger obstructions at the intermediate radii.
        e, _, _ = fit(radii, s)
        single = max(
            0.0, -min(s), (radii[-1] * s[0] - radii[0] * s[-1]) / (radii[0] + radii[-1])
        )
        assert e + 1e-12 >= single
        rows.append(
            {
                "register": scheme,
                "d": d,
                "count": n,
                "responses": s,
                "flat_error": e,
                "endpoint_or_sign_lower_bound": single,
                "dS_error_at_radius_2": fit(radii, s, 0.5)[0],
            }
        )
    return {
        "manifest": data["files"]["manifest.json"],
        "radii": radii,
        "zero_profiles": sum(r["count"] for r in rows if r["flat_error"] == 0),
        "positive_minimum_error": min(
            r["flat_error"] for r in rows if r["flat_error"] > 0
        ),
        "groups": rows,
    }


if __name__ == "__main__":
    report = audit()
    (HERE / "shells.json").write_text(json.dumps(report, indent=2) + "\n")
    print({k: v for k, v in report.items() if k != "groups"})
