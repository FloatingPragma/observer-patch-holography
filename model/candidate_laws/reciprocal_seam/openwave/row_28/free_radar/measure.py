"""Forecast a held tagged return from two earlier round trips of a free radial target."""

import argparse
from bisect import bisect_right
from fractions import Fraction as Q
from hashlib import sha256
import json
import math
from pathlib import Path

from mpmath import iv

from ..read_beacon_evidence import unwrap_clicks

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / "comoving_echo/results.json"
SOURCE_SHA = "657dda9a378dc350ea17123a28323dc144eb6e47ff68b8bba32cce6d9fad0cd6"
H_TEST = ("0", "0.01", "0.02", "0.04")
iv.dps = 40


def phase(value, duty):
    # Widen the registered simultaneous angular error (0.0082718536 rad)
    # and serialization roundoff before normalising the double-pulse hand.
    return (iv.mpf(str(value)) + iv.mpf(["-0.008273", "0.008273"])) / duty


def bounds(interval):
    return [
        math.nextafter(float(interval.a), -math.inf),
        math.nextafter(float(interval.b), math.inf),
    ]


def overlaps(left, right):
    return not (left.b < right.a or right.b < left.a)


def predict_duration(first, second, held_launch, h, middle_sign=1, held_sign=1):
    """Uses only the held launch; returns central duration in its own clock units."""
    s1, r1 = first
    s2, r2 = second
    d1, d2 = r1 - s1, r2 - s2
    if h == 0 and (middle_sign, held_sign) != (1, 1):
        t1, t2 = (r1 + s1) / 2, (r2 + s2) / 2
        v = (middle_sign * d2 - d1) / (2 * (t2 - t1))
        assert abs(v).b < 1
        return held_sign * (d1 + 2 * v * (held_launch - t1)) / (1 - held_sign * v)
    if h == 0:
        return d1 + (d2 - d1) * (held_launch - s1) / (s2 - s1)
    z1, z2, z3 = [iv.exp(h * s) for s in (s1, s2, held_launch)]
    k1, k2 = [z * iv.expm1(h * d) for z, d in ((z1, d1), (z2, d2))]
    p1, p2 = iv.exp(h * (s1 + r1)), iv.exp(h * (s2 + r2))
    assert p2.a > p1.b
    slope = held_sign * (middle_sign * k2 - k1) / (p2 - p1)
    denominator = z3 * (1 - slope * z3)
    assert denominator.a > 0
    relative = (held_sign * k1 + slope * (z3 * z3 - p1)) / denominator
    assert relative.a > -1
    return iv.log1p(relative) / h


def controls():
    # z=exp(H send), w=exp(H return); a and b set the freely moving target.
    launches = [Q(1), Q(4, 3), Q(16, 9)]
    a, b = Q(1, 8), Q(1, 8)
    returns = [(z + b) / (1 - a * z) for z in launches]
    assert all(w > z for w, z in zip(returns, launches)) and 1 + a * b > 0
    products = [z * w for z, w in zip(launches, returns)]
    differences = [w - z for z, w in zip(launches, returns)]
    fitted = (differences[1] - differences[0]) / (products[1] - products[0])
    base = differences[0] - fitted * products[0]
    predicted = (launches[2] + base) / (1 - fitted * launches[2])
    assert predicted == returns[2] == Q(137, 56)
    # Launches are equally spaced on the actual log clock.
    flat = returns[1] ** 2 / returns[0]
    assert flat == Q(343, 144) and flat != predicted
    held = [returns[0] * z / launches[0] for z in launches]
    wait_factors = [w / immediate for w, immediate in zip(returns, held)]
    assert wait_factors[0] == 1 and all(f >= 1 for f in wait_factors)
    # A second free trajectory with exponential midpoint clock spacings.
    # Y=exp(t)/2+exp(-t)/4 gives an exact benchmark even for a long arm.
    y = [v / 2 + 1 / (4 * v) for v in [Q(1), Q(2), Q(4)]]
    assert y[2] == Q(5, 2) * y[1] - y[0]
    r = list(map(lambda n: math.asinh(float(n)), y))
    wrong = 2.5 * r[1] - r[0]
    cross_launches = [Q(1), Q(3, 2), Q(2)]
    cross_a, cross_b = Q(-1, 8), Q(1, 4)
    signs = [1, -1, -1]
    crossing = [
        (z + sign * cross_b) / (1 - sign * cross_a * z)
        for sign, z in zip(signs, cross_launches)
    ]
    assert crossing == [Q(10, 9), Q(20, 13), Q(7, 3)] and 1 + cross_a * cross_b > 0

    def logarithm(q):
        return iv.log(iv.mpf(q.numerator) / q.denominator)

    stamps = [(logarithm(z), logarithm(w)) for z, w in zip(cross_launches, crossing)]
    held_duration = stamps[-1][1] - stamps[-1][0]
    assert overlaps(
        predict_duration(stamps[0], stamps[1], stamps[2][0], iv.mpf(1), -1, -1),
        held_duration,
    )
    assert not overlaps(
        predict_duration(stamps[0], stamps[1], stamps[2][0], iv.mpf(1)), held_duration
    )
    return dict(
        exponential_launches=list(map(str, launches)),
        exponential_returns=list(map(str, returns)),
        free_held_return=str(predicted),
        crossing_probe=dict(
            exponential_launches=list(map(str, cross_launches)),
            exponential_returns=list(map(str, crossing)),
            signed_sides=signs,
        ),
        flat_inertial_held_return=str(flat),
        supported_instantaneous_returns=list(map(str, held)),
        extra_wait_central_clock_units=[math.log(float(x)) for x in wait_factors],
        finite_arm=dict(
            dimensionless_Y=list(map(str, y)),
            radar_lengths_in_c_over_H=r,
            third_from_uncorrected_short_arm=wrong,
            short_arm_forecast_error=wrong - r[2],
        ),
    )


def excluded_tail(readings):
    """Exclude every larger H with a conservative middle-echo bound."""
    first, middle, last = (readings[i] for i in (0, 3, 6))
    ranges = [(r - s) / 2 for s, r in (first, middle, last)]
    times = [(r + s) / 2 for s, r in (first, middle, last)]
    gap = min((times[1] - times[0]).a, (times[2] - times[1]).a)
    middle_low = ranges[1].a
    end_high = max(ranges[0].b, ranges[2].b)
    assert end_high > middle_low > 0 and gap > 0
    excess = end_high - middle_low

    def rejected(h):
        e = iv.exp(h * gap)
        inverse = 1 / e
        amplitude = (e + inverse) / 2 * iv.exp(-h * excess)
        derivative = gap * (e - inverse) / (e + inverse) - excess
        return amplitude.a > (end_high / middle_low).b and derivative.a > 0

    # Smallest certified rate on a grid, not an estimate of physical H.
    lo, hi = 0, 10000
    assert rejected(iv.mpf(hi) / 100000)
    while hi - lo > 1:
        mid = (hi + lo) // 2
        if rejected(iv.mpf(mid) / 100000):
            hi = mid
        else:
            lo = mid
    assert rejected(iv.mpf(hi) / 100000)
    return dict(
        all_rates_at_or_above_excluded=hi / 100000,
        minimum_midpoint_gap_lower=bounds(gap)[0],
        minimum_middle_range=bounds(middle_low)[0],
        maximum_end_range=bounds(end_high)[1],
    )


def panel(record, copies, duty):
    (selected,) = [r for r in record["routes"] if r["slot"] == 0]
    marks = selected["challenges"]
    assert len(marks) == 7
    angle = unwrap_clicks(record["hand_clicks"][duty - 1], copies)
    readings = [(phase(angle[s], duty), phase(angle[r], duty)) for s, _, r in marks]
    # First, middle and last by index. The intervening second, third, fifth
    # and sixth remain independent consistency comparisons using the same two.
    first, middle = readings[0], readings[3]
    trials = {}
    bearings = {}
    for rate in H_TEST:
        h = iv.mpf(rate)
        comparisons = []
        for index in (1, 2, 4, 5, 6):
            s, r = readings[index]
            forecast = predict_duration(first, middle, s, h)
            observed = r - s
            comparisons.append(
                dict(
                    echo=index + 1,
                    forecast_duration=bounds(forecast),
                    observed_duration=bounds(observed),
                    separated=not overlaps(forecast, observed),
                )
            )
        trials[rate] = comparisons
        launch, observed_return = readings[-1]
        bearings[rate] = []
        for sign2, sign3 in ((1, 1), (1, -1), (-1, -1)):
            forecast = predict_duration(first, middle, launch, h, sign2, sign3)
            bearings[rate].append(
                dict(
                    signs=[1, sign2, sign3],
                    forecast_duration=bounds(forecast),
                    separated=not overlaps(forecast, observed_return - launch),
                )
            )
    # A single static flat duration and a common set of underlying timestamps
    # witness compatibility; merely intersecting separate forecast boxes is weaker.
    duration_intersection = [
        max(bounds(r - s)[0] for s, r in readings),
        min(bounds(r - s)[1] for s, r in readings),
    ]
    constant = iv.mpf("1.448")
    assert all((r - s).a < constant and constant < (r - s).b for s, r in readings)
    assert len({x for s, _, r in marks for x in (s, r)}) == 14
    return dict(
        duty=duty,
        flat_common_duration_witness=1.448,
        free_radial_excluded_tail=excluded_tail(readings),
        overlapping_individual_duration_intervals=duration_intersection,
        trials=trials,
        seventh_all_radial_bearings=bearings,
    )


def reporting_control(record, copies):
    # Rebook a passive tag on the next actual productive contact at the remote
    # end. Both arms use the same mounted-contact and clock-count transcripts.
    source = HERE.parents[2] / "cosmology/beacon-clock-audit.json"
    raw = source.read_bytes()
    assert sha256(raw).hexdigest() == record["clock_receipt_sha256"]
    audit = json.loads(raw)
    (seam,) = [s for s in audit["direct_seams"] if s["central_native_slot"] == 0]
    home_slots = seam["productive_contact_versions_at_center"]
    remote_slots = seam["productive_contact_versions_at_source"]
    local = unwrap_clicks(record["hand_clicks"][1], copies)
    remote = unwrap_clicks(record["remote_hand_clicks"], copies)
    (route,) = [r for r in record["routes"] if r["slot"] == 0]
    rows = []
    for start, heard, ordinary in route["challenges"]:
        assert remote_slots[bisect_right(remote_slots, start)] == heard
        assert home_slots[bisect_right(home_slots, heard)] == ordinary
        posted = remote_slots[bisect_right(remote_slots, heard)]
        delayed = home_slots[bisect_right(home_slots, posted)]
        extra = phase(local[delayed], 2) - phase(local[ordinary], 2)
        wait = phase(remote[posted], 1) - phase(remote[heard], 1)
        assert extra.a > 0 and wait.a > 0
        rows.append(
            dict(
                launch=start,
                heard=heard,
                ordinary_return=ordinary,
                deferred_post=posted,
                deferred_return=delayed,
                remote_wait=bounds(wait),
                extra_central_duration=bounds(extra),
            )
        )
    return dict(
        source_sha256=sha256(raw).hexdigest(),
        receiver_offset=audit["receiver_key_offset"],
        source_offset=seam["source_key_offset"],
        receipts=rows,
    )


def run():
    raw = SOURCE.read_bytes()
    assert sha256(raw).hexdigest() == SOURCE_SHA
    archive = json.loads(raw)
    assert (
        archive["phase_error_radians"] < 0.008273
        and archive["joint_confidence"] == 0.99
    )
    frequency_count = sum(
        2 * len(clicks)
        for record in archive["runs"].values()
        for clicks in [*record["hand_clicks"], record["remote_hand_clicks"]]
    )
    copies = archive["clock_trials_per_quadrature"]
    frequency_error = math.sqrt(math.log(2 * frequency_count / 0.01) / (2 * copies))
    angle_error = math.asin(math.sqrt(2) * frequency_error / (1 / (4 * math.sqrt(3))))
    assert frequency_count == archive["frequency_count"] == 780
    assert abs(angle_error - archive["phase_error_radians"]) < 1e-14
    for record in archive["runs"].values():
        for clicks in [*record["hand_clicks"], record["remote_hand_clicks"]]:
            phases = unwrap_clicks(clicks, copies)
            assert all(
                2 * angle_error < b - a < math.pi - 2 * angle_error
                for a, b in zip(phases, phases[1:])
            )
    runs = {}
    for label, record in archive["runs"].items():
        (selected,) = [r for r in record["routes"] if r["slot"] == 0]
        runs[label] = dict(
            receiver=record["receiver"],
            reflector=selected["beacon"],
            manifest_sha256=record["manifest_sha256"],
            launch_accept_return_versions=selected["challenges"],
            panels=[
                panel(record, archive["clock_trials_per_quadrature"], i) for i in (1, 2)
            ],
        )
    pstar = 1.6309682414
    scaling = []
    for level, ticks in ((1, 1), (2, 2), (202, 1), (202, 100)):
        x = math.ldexp(math.sqrt(math.pi / (5 * pstar)), -level) * ticks
        scaling.append(
            dict(
                level=level,
                assumed_proper_Planck_ticks=ticks,
                H_times_step=x,
                fractional_second_difference_of_Y=4 * math.sinh(x / 2) ** 2,
            )
        )
    return dict(
        release=archive["release"],
        input_sha256=SOURCE_SHA,
        simultaneous_confidence=0.99,
        simultaneous_hand_frequency_count=frequency_count,
        inherited_angular_bound=angle_error,
        baseline_echoes=[1, 4],
        primary_held_echo=7,
        comparison_rates_per_single_duty_radian=H_TEST,
        material=runs,
        native_one_contact_reply_delay=reporting_control(
            archive["runs"]["level202-r3000"], archive["clock_trials_per_quadrature"]
        ),
        exact_reference_controls=controls(),
        screen_scale_planning=scaling,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--archive", type=Path)
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Run with checks enabled")
    if args.archive:
        from ..comoving_echo.measure import measure as acquire

        if acquire(args.archive) != json.loads(SOURCE.read_bytes()):
            raise SystemExit("Mounted clocks, detector or enrolled repairs differ")
    output = json.dumps(run(), indent=2) + "\n"
    target = HERE / "readings.json"
    if args.write:
        target.write_text(output)
    elif target.read_text() != output:
        raise SystemExit("Native radar comparisons or controls changed")
    print(
        "Verified two native seven-echo panels per level, a held finite-arm forecast and delayed-reflector controls."
    )
