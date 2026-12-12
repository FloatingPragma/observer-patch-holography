"""Read the changes with pulse age on two independently reduced disks."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
SOURCE = (
    HERE.parents[1]
    / "row_26/vacuum_release/retarded/cold/region/disk/causal/readings.json"
)
DIGEST = "ae29229eb6e679751a6c6fa99979409f4b02dd2959aa4be18c6b5839fbff240c"


def cells(radius):
    # One registered regular face carries the corners of two owners.
    coords = range(-2 * radius, 2 * radius + 1)
    return 2 * sum(i * i + i * j + j * j <= radius**2 for i in coords for j in coords)


def curvature(B, x, y):
    """Return k a² from squared radius ratio B and signed slopes x,y."""
    if B <= 1 or not 0 < y < x:
        raise ValueError("expected two nested cuts and positive decreasing changes")
    return (x * x - B * y * y) / (B * (x * x - y * y))


def area(x, q, u):
    """Return A_a / l_P² using u = 3 delta V / (4 pi a³)."""
    return 6 * x / (q * u)


def minimum(points):
    """Sharp common additive allowance for a positive line through the boxes."""
    changes = []
    for i, j in combinations(range(len(points)), 2):
        x, y = (a - b for a, b in zip(points[i], points[j], strict=True))
        assert x > 0 and y > 0
        changes.append(((i, j), x, y))
    eps, first, second = max(
        (abs(y * v - x * w) / (2 * (x + y + v + w)), p, q)
        for (p, x, y), (q, v, w) in combinations(changes, 2)
    )
    z = max((y - 2 * eps) / (x + y) for _, x, y in changes)
    assert 0 < z < 1
    assert all(abs(y - z * (x + y)) <= 2 * eps for _, x, y in changes)
    return eps, (first, second), z / (1 - z)


def compare(chart, profile, B):
    active = [r for r in chart["records"] if r["profile"] == profile]
    assert [r["age"] for r in active] == list(range(len(active)))
    points = [(r["inner"], r["outer"]) for r in active]
    eps, witness, ratio = minimum(points)
    inferred = []
    for i, (a, b) in enumerate(points[1:], 1):
        x, y = points[0][0] - a, points[0][1] - b
        z = curvature(B, x, y)
        assert z < 0
        # The smallest allowed ratio still has B r² > 1 after this allowance.
        e = F(12, 10**6)
        assert y > 2 * e and B * (y - 2 * e) ** 2 > (x + 2 * e) ** 2
        inferred.append(
            dict(age=i, outer_over_inner=float(y / x), k_a_squared=float(z))
        )
    return dict(
        period=chart["period"],
        profile=profile,
        from_age_zero=inferred,
        sharp_error=str(eps),
        sharp_error_approx=float(eps),
        binding_age_pairs=[list(x) for x in witness],
        attaining_ratio=str(ratio),
    )


def control():
    # A known positive-curvature calibration, then a doubled pixel
    # with the same area ratio and a halved fractional volume change.
    B = F(16, 9)
    z = F(9, 25)
    qa, qb = F(4, 5), F(3, 5)
    assert qa * qa == 1 - z and qb * qb == 1 - B * z
    trials = []
    for p, u in [(F(8, 5), F(1, 24)), (F(16, 5), F(1, 48))]:
        x = p * 9 * qa * u / 6
        y = p * 16 * qb * u * F(3, 4) ** 3 / 6
        assert curvature(B, x, y) == z
        measured = area(x, qa, u)
        assert measured / 9 == p
        trials.append(
            dict(
                x=str(x),
                y=str(y),
                u=str(u),
                pixel=str(measured / 9),
                lambda_in_pi_per_planck_area=str(12 * z / measured),
            )
        )
    return trials


def record():
    raw = SOURCE.read_bytes()
    assert sha256(raw).hexdigest() == DIGEST
    data = json.loads(raw, parse_float=F)
    assert data["launch"]["work"] == "1/18"
    a, b = map(cells, (8, 16))
    B = F(b, a)
    for chart in data["charts"]:
        inner, outer = chart["radii"]
        assert abs((outer / inner) ** 2 - B) < F(1, 10**14)
    return dict(
        source_sha256=DIGEST,
        owner_counts=[a, b],
        area_ratio=str(B),
        comparisons=[
            compare(c, p, B) for c in data["charts"] for p in ("one", "smooth")
        ],
        controls=control(),
    )


if __name__ == "__main__":
    print(json.dumps(record(), indent=2))
