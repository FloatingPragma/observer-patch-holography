"""Three inertial fits to the same seven prefixes and one additional origin."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

from . import dimension_volume as d

OUT = Path(__file__).with_suffix(".json")
SLACK = F(1, 5000)
DRIFT = F(58, 10**9)
UNIT = 10**10


def margin(panel, z):
    pts = d.placement(z)

    def check(a, b, n):
        dist2 = F(d.square(a, b), 10**6)
        assert (n - 1 + SLACK) ** 2 < dist2 < (n - SLACK) ** 2

    for i, j in combinations(range(7), 2):
        check(pts[i], pts[j], panel["direct_records"][i][j])
    for p, m in zip(pts, panel["extra_home"]["arrivals"], strict=True):
        check(p, d.order.HOME, m - d.order.EMISSION)
        assert d.order.EMISSION < m - d.order.EMISSION - 1


def held(panel):
    row = panel["thirds"][1]["witnesses"]["lower"]
    a, n, _, _, b, _, _ = row["arrivals"]
    assert (row["origin"], a, n, b) == (1444937728, 5475, 5474, 9201)
    pts = d.placement(d.LOW)
    length = F(pts[4][0], 1000)
    k = length - (b - 1 - a)
    lower = F(a - 1, 2)
    angle = F(62, 1000)
    assert 0 < k and 2 * k * (1 / length + 1 / lower) < angle**2
    assert d.square(pts[0], pts[1]) < 1000**2
    assert F(pts[1][0], 1000) - angle == F(468, 1000)
    return dict(origin=row["origin"], C=a, N1=n, B=b, compatible_signs=[])


def bounds(lo, hi):
    return [int(lo * UNIT // 1), int(-(-hi * UNIT // 1))]


def read():
    _, panel, _ = d.records()
    prior = json.loads(d.OUT.read_bytes())
    assert prior == json.loads(json.dumps(d.read()))
    h = panel["productive_ticks"]
    end = min(h)
    n = h[2]
    assert n == h[3] == 13951 and end == h[5] == 10237
    for z in (d.LOW, d.HIGH):
        margin(panel, z)
    speed = F(d.HIGH - d.LOW, 1000 * n)
    upper = 1 + speed**2 / 2
    assert n * (upper - 1) < DRIFT < SLACK
    factor = F(d.placement(d.LOW)[4][0] * abs(d.placement(d.LOW)[2][1]), 3 * 10**6)
    fits = []
    for sign, z in [(-1, d.HIGH), (0, (d.HIGH + d.LOW) // 2), (1, d.LOW)]:
        start = F(z, 1000)
        delta = sign * end * speed
        lo, hi = sorted((delta / upper, delta))
        fits.append(
            dict(
                direction=sign,
                volume_start=str(factor * start),
                volume_end=bounds(factor * (start + lo), factor * (start + hi)),
                fractional_change=bounds(lo / start, hi / start),
            )
        )
    return dict(
        prior_sha256=sha256(d.OUT.read_bytes()).hexdigest(),
        panel_sha256=prior["panel_sha256"],
        manifest_sha256=prior["manifest_sha256"],
        seven_prefixes=h,
        extra_origin=prior["extra_origin"],
        tetrahedron=prior["tetrahedron"],
        last_shared_chart_time=end,
        proper_slope_magnitude=str(speed),
        slack_above=str(SLACK),
        clock_drift_below=str(DRIFT),
        interval_unit=UNIT,
        fits=fits,
        held_out=held(panel),
        observed_sign=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
