"""Simultaneous angular confidence sets for the archived seven-tag experiment."""

import argparse
from hashlib import sha256
from itertools import combinations
import json
from math import ceil
from pathlib import Path

from mpmath import iv

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parents[1] / "comoving_echo/results.json"
DIGEST = "657dda9a378dc350ea17123a28323dc144eb6e47ff68b8bba32cce6d9fad0cd6"
N = 8388608
PAIRS = 390
SCALE = 10**6
OLD = 8273
ANGLE = 5677
MARGINAL = 7700


def check(ok, description):
    if not ok:
        raise ValueError(description)


def upper(x, digits=12):
    """Decimal display, checked outwards after the integer rounding."""
    power = 10**digits
    t = ceil(float(x.b) * power) + 1
    check(x.b < iv.mpf(t) / power, "Display bound")
    return f"{t // power}.{t % power:0{digits}d}"


def failure(pad, independent=True):
    """Use 1e-10 absolute probability slack in each Bernoulli parameter."""
    slack = iv.mpf("1e-10")
    x = iv.sin(iv.mpf(pad) / SCALE) / iv.sqrt(48) - iv.sqrt(2) * slack
    check(x.a > 0, "Unresolved angle")
    if independent:
        return 2 * PAIRS * iv.exp(-2 * N * x * x)
    y = x / iv.sqrt(2)
    p = iv.mpf(1) / 6 + 1 / iv.sqrt(48) + slack
    var = iv.mpf(".215")
    check(p.b < iv.mpf(".5") and (p * (1 - p)).b < var, "Variance bound")
    return 4 * PAIRS * iv.exp(-N * y * y / (2 * (var + y / 3)))


def angles(clicks):
    phases = []
    for c, s in clicks:
        check(0 <= c <= N and 0 <= s <= N, "Counter out of range")
        x = iv.atan2(6 * s - N, 6 * c - N)
        if phases:
            while x.b < phases[-1].a:
                x += 2 * iv.pi
            dx = x - phases[-1]
            guard = iv.mpf(2 * OLD) / SCALE
            check(guard.b < dx.a and dx.b < (iv.pi - guard).a, "Unresolved winding")
        phases.append(x)
    return phases


def sh(x):
    return (iv.exp(x) - iv.exp(-x)) / 2


def envelope(points, indices, pad):
    """Extremal half-times of the two outer tags and the middle tag."""
    (u, x), (v, y), (w, z) = [points[i] for i in indices]
    a, b = v - u, w - v
    d = w - u
    check(
        (x + pad + y + pad).b < a.a and (y + pad + z + pad).b < b.a,
        "Overlapping echoes",
    )
    x, y, z = x + pad, y - pad, z + pad
    check(y.a > 0, "Empty middle echo")
    for gap, arm in [(b, x), (a, z)]:
        check(d.a > max(gap.b, arm.b) and (d + y).a > (gap + arm).b, "Monotonicity")

    def ratio(rate):
        h = iv.mpf(rate) / SCALE
        return (sh(h * b) * sh(h * x) + sh(h * a) * sh(h * z)) / (sh(h * d) * sh(h * y))

    return ratio


def limit(points, pad):
    rows = []
    for indices in combinations(range(7), 3):
        ratio = envelope(points, indices, pad)
        lo, hi = 0, 50000
        while hi - lo > 1:
            mid = (hi + lo) // 2
            if ratio(mid).b < 1:
                hi = mid
            else:
                lo = mid
        check(lo > 0 and ratio(lo).a > 1 and ratio(hi).b < 1, "Grid unresolved")
        rows.append((hi, indices, upper(ratio(hi))))
    edge, ids, bound = min(rows)
    check(len(rows) == 35 and iv.mpf(bound) < 1, "Unproved exclusion")
    return dict(
        triples=len(rows),
        tags=[i + 1 for i in ids],
        exclude_from=edge / SCALE,
        ratio_upper=bound,
    )


def comoving(points, pad):
    """Bound equal light integrals for the same comoving beacon."""
    candidates = []
    for i, j in combinations(range(7), 2):
        a, x = points[i]
        b, y = points[j]
        # Short early interval and long late interval maximize I_j / I_i.
        check((a + x + pad).b < (b - y - pad).a, "Comoving order")

        def ratio(k):
            h = iv.mpf(k) / 10**9
            return iv.exp(-h * (b - a)) * sh(h * (y + pad)) / sh(h * (x - pad))

        lo, hi = 0, 10000000
        while hi - lo > 1:
            mid = (hi + lo) // 2
            if ratio(mid).b < 1:
                hi = mid
            else:
                lo = mid
        check(lo > 0 and ratio(lo).a > 1 and ratio(hi).b < 1, "Comoving grid")
        candidates.append((hi, [i + 1, j + 1], upper(ratio(hi))))
    edge, tags, bound = min(candidates)
    check(iv.mpf(bound) < 1, "Comoving cap")
    return dict(
        pairs=len(candidates), tags=tags, exclude_from=edge / 10**9, ratio_upper=bound
    )


def panel(clicks, marks, duty):
    phases = angles(clicks)
    points = [
        ((phases[r] + phases[s]) / (2 * duty), (phases[r] - phases[s]) / (2 * duty))
        for s, _, r in marks
    ]
    pad = iv.mpf(ANGLE) / (SCALE * duty)
    # All 14 stamps are distinct. A common return duration can be realized
    # at fixed midpoints, hence also in the two larger boxes.
    flat = iv.mpf(".724")
    check(all(abs(x - flat).b < pad.a for m, x in points), "Flat control fails")
    out = dict(duty=duty, flat_duration=1.448)
    for name, rad in (("angular", ANGLE), ("marginal", MARGINAL), ("previous", OLD)):
        out[name] = limit(points, iv.mpf(rad) / (SCALE * duty))
    return out, points


def run(raw):
    check(sha256(raw).hexdigest() == DIGEST, "Changed raw receipt")
    d = json.loads(raw)
    check(
        d["clock_trials_per_quadrature"] == N and d["frequency_count"] == 2 * PAIRS,
        "Budget",
    )
    check(d["preselected_gateway"] == 0, "Beacon selection")
    tail = failure(ANGLE)
    other = failure(MARGINAL, False)
    check(tail.b < iv.mpf(".01") and other.b < iv.mpf(".01"), "Coverage")
    results = {}
    count = 0
    for level, run in d["runs"].items():
        (route,) = [r for r in run["routes"] if r["slot"] == 0]
        marks = route["challenges"]
        check(
            len(marks) == 7 and len({i for s, _, r in marks for i in (s, r)}) == 14,
            "Tag roster",
        )
        count += len(angles(run["remote_hand_clicks"]))
        panels = []
        for duty, clicks in enumerate(run["hand_clicks"], 1):
            count += len(clicks)
            data, points = panel(clicks, marks, duty)
            if level == "level202-r3000" and duty == 2:
                data["comoving_angular"] = comoving(
                    points, iv.mpf(ANGLE) / (SCALE * duty)
                )
                # At tags 1,4,7 even 0.008272 is too small a raw error
                # allowance to make the old illustrative rate possible.
                ratios = []
                for pad in (ANGLE, 8272, OLD):
                    r = envelope(points, (0, 3, 6), iv.mpf(pad) / (SCALE * duty))(8538)
                    check(r.b < 1 if pad < OLD else r.a > 1, "Earlier example")
                    ratios.append([pad / SCALE, upper(r)])
                prob = failure(8272)
                check(prob.b < iv.mpf("3.21e-8"), "Tail")
                data["old_example"] = dict(
                    rate=0.008538,
                    tags=[1, 4, 7],
                    pad_and_ratio_upper=ratios,
                    required_raw_error_greater_than=0.008272,
                    simultaneous_tail_upper=upper(prob, 15),
                )
            panels.append(data)
        results[level] = dict(
            manifest=run["manifest_sha256"],
            receiver=run["receiver"],
            beacon=route["beacon"],
            tags=marks,
            panels=panels,
        )
    check(count == PAIRS, "Phase count")
    return dict(
        release=d["release"],
        source_sha256=DIGEST,
        pairs=count,
        copies_per_axis=N,
        raw_angular_pad=ANGLE / SCALE,
        angular_failure_upper=upper(tail),
        raw_marginal_pad=MARGINAL / SCALE,
        marginal_failure_upper=upper(other),
        previous_raw_pad=OLD / SCALE,
        rate_unit="per reference radian",
        levels=results,
    )


def result(raw=None):
    before = iv.dps
    iv.dps = 40
    try:
        return run(SOURCE.read_bytes() if raw is None else raw)
    finally:
        iv.dps = before


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    text = json.dumps(result(), indent=2, allow_nan=False) + "\n"
    if args.verify:
        check((HERE / "readings.json").read_text() == text, "Changed result")
        print(
            "Verified 390 angles and all 35 triples on each of four panels for three allowances."
        )
    else:
        print(text, end="")
