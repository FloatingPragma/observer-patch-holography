"""Exact order witnesses for the seven histories and one more home record."""

from fractions import Fraction
from itertools import combinations
import json
from math import isqrt
from pathlib import Path

from .ranges import IDS, require


# Supplied comparison coordinates in thousandths of one tick at unit speed.
# These are exact witnesses of possibility, not observer measurements.
PLANE = [
    (0, 0),
    (400, 850),
    (400, -850),
    (950, 0),
    (3727100, 0),
    (3726150, 0),
    (3728050, 0),
]
SPACE = [
    (0, 0, 0),
    (530, 847, 0),
    (530, -680, 505),
    (530, -680, -505),
    (3727270, 0, 0),
    (3726528, 670, 0),
    (3728002, -681, 0),
]
HOME = (4561776, 4314548, 0)
EMISSION = 3000


def delay(p, q):
    sq = sum((x - y) ** 2 for x, y in zip(p, q, strict=True))
    return 0 if not sq else isqrt(sq - 1) // 1000 + 1


def check(report):
    require(tuple(report["offsets"]) == IDS, "seven receivers")
    distances = report["direct_records"]
    for points in (PLANE, SPACE):
        require(
            [[delay(a, b) for b in points] for a in points] == distances,
            "order thresholds",
        )
    extra = report["extra_home"]
    require(extra["origin"] == 1510014976, "external origin")
    projected = [delay(HOME, p) for p in SPACE]
    require(
        min(projected) > EMISSION, "source home must be incomparable with panel homes"
    )
    require([m + EMISSION for m in projected] == extra["arrivals"], "external arrival")
    require(
        all(
            0 < t <= h
            for t, h in zip(extra["arrivals"], report["productive_ticks"], strict=True)
        ),
        "uncertified arrival",
    )
    # Planar obstruction uses just receivers 0, 2, 3, 4 and the external home.
    a, b = extra["arrivals"][0], extra["arrivals"][4]
    d = distances[0][4]
    for i in (2, 3):
        require(
            distances[0][i] == 1
            and distances[4][i] == d - 1
            and extra["arrivals"][i] == a + 1,
            "the two delayed suppliers",
        )
    require(distances[2][3] == 2, "supplier separation")
    h = report["productive_ticks"]
    require(
        d < b
        and b + d <= h[0]
        and b <= h[4]
        and 0 <= a - d + 1 <= h[4]
        and 5 <= a <= h[0] - 5
        and a + 4 <= min(h[2], h[3]),
        "affine calibration records",
    )
    lower_r = a - 1 - (b + Fraction(3, 2)) / 2
    lower_cos = Fraction(2 * (a - b) - 3, 2 * d)
    require(lower_r > d and lower_r > 2000, "angular error radius")
    require(lower_cos - Fraction(1, 1000) > Fraction(1, 2), "angular separation")
    # The post-fit second challenge compares an external arrival against
    # these exact same spatial witnesses, with unrestricted emission time.
    second = report["thirds"][0]["witnesses"]["lower"]
    n1, n2, n3 = second["arrivals"][1:4]
    require(second["origin"] == 1451491328 and n2 == n1 + 2 == n3 + 2, "second arrival")

    def delta(i, j):
        return tuple(x - y for x, y in zip(SPACE[i], SPACE[j], strict=True))

    require(
        delta(2, 3) == (0, 0, 1010) and delta(3, 1) == (0, -1527, -505),
        "held placement",
    )
    # Exact inequalities used to rule out any added position.
    require(1527**2 + 505**2 - 10**2 - 10050 > 2576000, "transverse bound")
    require(
        970 > Fraction(31, 100) * 3054 and 2576 > Fraction(8, 10) * 3054,
        "transverse slope",
    )
    require(
        Fraction(1005, 100000)
        < Fraction(8, 10) * (1 - Fraction(101, 100) * Fraction(97, 100))
        and 31**2 + 97**2 > 100**2,
        "incompatible directions",
    )
    # Replay the complete causal pair counts using earlier source indices,
    # independently of the closed-form sum in ranges.py.
    ancestor = report["record_order"]["ancestor_pairs"]
    for i, j in combinations(range(7), 2):
        for s, t in [(i, j), (j, i)]:
            require(
                sum(
                    min(h[s] + 1, max(0, k - distances[t][s] + 1))
                    for k in range(h[t] + 1)
                )
                == ancestor[s][t],
                "cross-receiver dependencies",
            )
    return dict(
        seven_only_min_static_spatial_dimension=2,
        with_extra_home=3,
        second_home_rejects_fixed_placement=second["origin"],
        comparison="exact order, stationary inertial receivers, free positive constant rates and epochs",
    )


if __name__ == "__main__":
    print(
        json.dumps(
            check(json.loads(Path(__file__).with_name("ranges.json").read_bytes())),
            indent=2,
        )
    )
