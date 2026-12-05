"""Bound how close the recorded Level 202 segments come to the lapse test."""

from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

from ..signed_loop import require

HERE = Path(__file__).resolve().parent
CHART = HERE.parent / "shell_mass/chart98.json"
CENTRE = (-41000, -11000, 45000)
SCALE = 1000
RIM = Q(1, 2)  # coordinate radius of the interior test
CLEARANCE = Q(26, 25)
K_MAX = Q(2, 10**7)  # outward ceiling on held stereographic k


def sumsq(x):
    return sum(t * t for t in x)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def compare():
    raw = CHART.read_bytes()
    rows = json.loads(raw)
    require(len(rows) == 98, "Changed 98-event fit")
    closest = {}
    longest_sq = 0
    for a, b in combinations(rows, 2):
        u = [x - c for x, c in zip(a[3:], CENTRE, strict=True)]
        v = [y - x for x, y in zip(a[3:], b[3:], strict=True)]
        length_sq = sumsq(v)
        fraction = max(0, min(1, Q(-dot(u, v), length_sq))) if length_sq else 0
        dist = Q(
            sumsq([x + fraction * y for x, y in zip(u, v, strict=True)]), SCALE * SCALE
        )
        require(
            dist > CLEARANCE**2, "A recorded chart chord enters the comparison region"
        )
        cls = "timelike" if (b[2] - a[2]) ** 2 > length_sq else "spacelike"
        if cls not in closest or dist < closest[cls][0]:
            closest[cls] = (dist, a[:2], b[:2])
        longest_sq = max(longest_sq, length_sq)
    # For any z of radius at most RIM the broken Euclidean path via z has
    # squared length at least D²+4 dist(z, segment)². Use the global lower
    # and upper conformal factors of the curved-ball chart in the comparison.
    held_k = Q(
        str(
            json.loads((CHART.parent / "readings.json").read_text())["source"][
                "spacetime"
            ]["chart_98"]["constant_curvature_witness"]["stereographic_k"]
        )
    )
    require(0 < held_k < K_MAX, "Held conformal metric exceeds the analytic bound")
    margin = 4 * (CLEARANCE - RIM) ** 2 - Q(longest_sq, SCALE * SCALE) * (
        (1 + 4 * K_MAX) ** 2 - 1
    )
    require(margin > 0, "Detour bound cannot exclude interior geodesics")
    return dict(
        chart_sha256=sha256(raw).hexdigest(),
        original_pairs=len(rows) * (len(rows) - 1) // 2,
        squared_length_max=str(Q(longest_sq, SCALE * SCALE)),
        chord_clearance_lower=str(CLEARANCE),
        detour_support_radius=str(RIM),
        shortest_distances={
            name: dict(squared_distance=str(v[0]), endpoints=v[1:])
            for name, v in closest.items()
        },
        checked_k_upper=str(K_MAX),
        squared_detour_slack=str(margin),
        proposed_central_vs_quarter_radius_rate_ratio="39999/40000",
    )
