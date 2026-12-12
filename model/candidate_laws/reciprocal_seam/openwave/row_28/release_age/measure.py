"""Conditional release age and two held-calibration controls, in reference radians."""

import json
import argparse
from pathlib import Path
from hashlib import sha256
from itertools import combinations
from mpmath import iv
from ..sky_radar.angular import check as clock

HERE = Path(__file__).resolve().parent
MANIFEST = "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47"


def input_clock():
    raw = clock.SOURCE.read_bytes()
    assert sha256(raw).hexdigest() == clock.DIGEST
    full = json.loads(raw)
    d = full["runs"]["level202-r3000"]
    assert d["manifest_sha256"] == MANIFEST and full["preselected_gateway"] == 0
    (route,) = [r for r in d["routes"] if r["slot"] == 0]
    assert full["clock_trials_per_quadrature"] == clock.N
    assert clock.failure(clock.ANGLE).b < iv.mpf(".01")
    times = [x / 2 for x in clock.angles(d["hand_clicks"][1])]
    marks = route["challenges"]
    points = [
        ((times[j] + times[i]) / 2, (times[j] - times[i]) / 2) for i, _, j in marks
    ]
    margin = iv.mpf(clock.ANGLE) / (2 * clock.SCALE)
    assert len(marks) == 7 and len(set(k for i, _, j in marks for k in (i, j))) == 14
    assert min(x.a for _, x in points) > margin.b
    return points, margin, times[0], route["beacon"]


def compare(points, d):
    # tau is time since release at the earliest allowed first send.
    ref = points[0][0] - points[0][1] - d
    results = []
    for i, j in combinations(range(7), 2):
        u, x = points[i]
        v, y = points[j]
        a, b = u - x + d - ref, u + x - d - ref
        c, e = v - y - d - ref, v + y + d - ref
        assert b.a > a.b and c.a > b.b and e.a > c.b

        def ratio(t):
            return ((e - c) / (b - a)) * ((t + a) / (t + c)) * ((t + b) / (t + e))

        lo, hi = 1, 100000
        while hi - lo > 1:
            mid = (hi + lo) // 2
            if ratio(mid).b < 1:
                lo = mid
            else:
                hi = mid
        assert ratio(lo).b < 1 and ratio(hi).a > 1
        results.append((lo, [i + 1, j + 1], clock.upper(ratio(lo))))
    k, tags, bound = max(results)
    assert iv.mpf(bound) < 1
    home_lower = k - ref
    assert home_lower.a > 0
    return dict(
        tags=tags,
        first_send_age_above=k,
        late_to_early_upper=bound,
        release_before_hand_phase_zero_by_more_than=int(home_lower.a),
        comparisons=len(results),
    )


def signal(rate, a, b):
    # s = [coth(Ka/2)-coth(Kb/2)]/2
    return 1 / (iv.exp(rate * a) - 1) - 1 / (iv.exp(rate * b) - 1)


def control(points, d, flat):
    gap = iv.mpf(20000)
    mid = gap + 26
    half = iv.mpf(".724")
    if flat:
        # A continuous root for a flat uniformly accelerated receiver.
        left, right = iv.mpf("3.60e-9"), iv.mpf("3.62e-9")
        for _ in range(90):
            value = (left + right) / 2
            z = signal(value, mid - half, mid + half)
            if z.a > 1:
                left = value
            else:
                assert z.b < 1
                right = value
        assert signal(left, mid - half, mid + half).a > 1
        assert signal(right, mid - half, mid + half).b < 1
        rate = iv.mpf([left.a, right.b])
        s = iv.mpf(1)
    else:
        rate = iv.mpf("5e-5")
        s = signal(rate, mid - half, mid + half)
        assert 0 < s.a and s.b < 1
    # Solve each return at the measured midpoint. Increasing its half
    # length increases the signal. Certify both endpoints explicitly.
    slack = iv.mpf(".0001")
    for m, x in points:
        lo = x - d + slack
        hi = x + d - slack
        t = gap + m
        assert signal(rate, t - lo, t + lo).b < s.a
        assert signal(rate, t - hi, t + hi).a > s.b
    if not flat:
        assert (rate * iv.sqrt(1 - s * s)).a > iv.mpf(".00004999999988")
    return dict(
        flat=flat,
        K_upper=clock.upper(rate, 18),
        s_upper=clock.upper(s, 15) if not flat else "1",
        vacuum_rate_upper=clock.upper(rate * iv.sqrt(1 - s * s), 16)
        if not flat
        else "0",
        matches=len(points),
        endpoint_slack_at_least=0.0001,
    )


def run():
    previous = iv.dps
    try:
        iv.dps = 70
        points, margin, home, beacon = input_clock()
        age = compare(points, margin)
        # Bound the station's own first recorded phase as well.
        bound = age["release_before_hand_phase_zero_by_more_than"] - 1
        assert (home - margin).a > -1
        cap = clock.comoving(points, margin)
        max_support = 2 * (points[0][1] + margin) / age["first_send_age_above"] ** 2
        return dict(
            manifest=MANIFEST,
            clock_input_sha256=clock.DIGEST,
            beacon=beacon,
            age=age,
            before_home_by_more_than=bound,
            exclude_K_from=cap["exclude_from"],
            exponential_integral_ratio_upper=cap["ratio_upper"],
            support_per_radian_below=clock.upper(max_support, 14),
            controls=[control(points, margin, x) for x in (True, False)],
        )
    finally:
        iv.dps = previous


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    p = argparse.ArgumentParser()
    p.add_argument("--manifest", type=Path)
    file = p.parse_args().manifest
    if file:
        assert sha256(file.read_bytes()).hexdigest() == MANIFEST
    print(json.dumps(run(), indent=2))
