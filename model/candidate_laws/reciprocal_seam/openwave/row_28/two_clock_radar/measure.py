"""Test two radar echoes and the elapsed time on the reflector's independent hand."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

from mpmath import iv

from ..free_radar import measure as radar
from ..read_beacon_evidence import unwrap_clicks

HERE = Path(__file__).resolve().parent
OUT = HERE / "readings.json"
EPS = iv.mpf("0.008273")


def sinh(x):
    return iv.expm1(2 * x) * iv.exp(-x) / 2


def cosh(x):
    return (iv.exp(x) + iv.exp(-x)) / 2


def asinh(x):
    return iv.log1p(x + x * x / (1 + iv.sqrt(1 + x * x)))


def atanh(x):
    return (iv.log1p(x) - iv.log1p(-x)) / 2


def maximum(first, last, h):
    # Angles coincide for the latest attainable clock reading. A general
    # spherical angle only decreases it; a supported track can take less.
    s1, r1 = first
    s2, r2 = last
    ds, dr = s2 - s1, r2 - r1
    assert ds.a > 0 and dr.a > 0
    if h == 0:
        return iv.sqrt(ds * dr)
    x1, x2 = (r1 - s1) / 2, (r2 - s2) / 2
    half = sinh(h * ds / 2) * sinh(h * dr / 2) / (cosh(h * x1) * cosh(h * x2))
    return 2 * asinh(iv.sqrt(half)) / h


def upper(first, last, h):
    # For one fixed H map all four allowed timestamp boxes to null
    # coordinates. The earliest first and latest last event enclose every
    # allowed pair, including uncertainties in the central measured radii.
    early = tuple(x.a for x in first)
    late = tuple(x.b for x in last)
    return maximum(early, late, h)


def threshold(first, last, remote):
    # The maximum proper time decreases strictly with H between noncentral
    # reflection events. Accept a grid exclusion only on disjoint enclosures.
    low, high = 0, 1000
    assert upper(first, last, iv.mpf(0)).b >= remote.a
    while upper(first, last, iv.mpf(high) / 100000).b >= remote.a:
        high *= 2
        assert high < 1000000
    while high - low > 1:
        mid = (low + high) // 2
        if upper(first, last, iv.mpf(mid) / 100000).b < remote.a:
            high = mid
        else:
            low = mid
    h = iv.mpf(high) / 100000
    lim = upper(first, last, h)
    assert lim.b < remote.a
    return dict(
        first_excluded_grid_rate=high / 100000,
        maximum_proper_time=radar.bounds(lim),
        observed_beacon_interval=radar.bounds(remote),
    )


def ideal_rate():
    # Independently specified generator gap and single appointment exposure.
    return (5 - iv.sqrt(5)) * iv.pi / 12


def free_witness(central, remote, marks, h):
    # One and the same free orbit, launched at rest at the midpoint epoch.
    # Each clock origin is independent. The central radial chart times are
    # assigned to the reflection events, not read from the receiver's tape.
    step = ideal_rate()
    anchor = iv.mpf(marks[3][1]) * step
    margins = []
    stamps = []
    for start, heard, returned in marks:
        t = iv.mpf(heard) * step
        if h == 0:
            x = step
            beacon = t
        else:
            u = h * (t - anchor)
            x = asinh(sinh(h * step) * cosh(u)) / h
            beacon = anchor + atanh(sinh(u) / (cosh(u) * cosh(h * step))) / h
        values = [t - x, t + x, beacon]
        boxes = [central[start], central[returned], remote[heard]]
        for value, box in zip(values, boxes, strict=True):
            margin = min((value.a - box.a).a, (box.b - value.b).a)
            assert margin > 0
            margins.append(float(margin))
        stamps.append(values)
    for i, j in combinations(range(len(marks)), 2):
        a, b = stamps[i], stamps[j]
        geometric = maximum(a[:2], b[:2], h)
        assert radar.overlaps(geometric, b[2] - a[2])
    return dict(
        rate_per_single_duty_radian=round(float(h.a), 6),
        smallest_interior_stamp_margin=min(margins),
        verified_all_pairs=len(marks) * (len(marks) - 1) // 2,
    )


def uniform_witness(central, remote, marks):
    # Analytic uniform bounds, including H=0. The finite-sample interpolation
    # assigns a real geodesic for each positive H in this entire interval.
    upper_rate = iv.mpf("0.003")
    step = ideal_rate()
    anchor = marks[3][1] * step
    lowest_lapse = 1 / cosh(upper_rate * step)
    minimum_margin = iv.mpf(1)
    for start, heard, returned in marks:
        t = heard * step
        delta = abs(t - anchor)
        radius_max = step * cosh(upper_rate * delta)
        rate_min = lowest_lapse / (
            1 + (1 - lowest_lapse**2) * sinh(upper_rate * delta) ** 2
        )
        clock_slip = delta * (1 - rate_min)
        enclosures = [
            (t - radius_max, t - step),
            (t + step, t + radius_max),
            (t - clock_slip, t + clock_slip),
        ]
        boxes = [central[start], central[returned], remote[heard]]
        for (lo, hi), box in zip(enclosures, boxes, strict=True):
            margin = min((lo.a - box.a).a, (box.b - hi.b).a)
            assert margin > 0
            minimum_margin = min(minimum_margin, margin)
    return dict(
        all_rates_inclusive=["0", "0.003"],
        named_reflections=len(marks),
        raw_clock_stamps=len(marks) * 3,
        smallest_proved_interior_margin=radar.bounds(minimum_margin)[0],
    )


def uncalibrated_gain(central, remote, marks):
    # In units of the independently supplied appointment spacing, all the
    # native clock boxes contain these exact *raw* readouts.
    step = ideal_rate()
    for s, k, r in marks:
        for v, box in ((s, central[s]), (r, central[r]), (k, remote[k])):
            assert box.a < (step * v).a and (step * v).b < box.b
        assert k - s == r - k == 1
    speed = Q(24, 25)
    moving_factor = Q(7, 25)
    gain = Q(2, 3)
    assert speed**2 + moving_factor**2 == 1
    rows = []
    for (_, k, r), (next_s, next_k, _) in zip(marks, marks[1:]):
        dt = next_k - k
        desired = dt * gain
        wait = dt - 2 / speed
        # Fast trips in and out plus waiting at the centre realise at least
        # 'wait'; replacing the whole wait with fast short trips gives at
        # most dt*sqrt(1-v^2), since the radial lapse never exceeds one.
        assert dt * moving_factor < desired < wait and next_s - r == dt - 2
        rows.append(
            dict(
                midpoint_gap=dt,
                remote_proper_duration=str(desired),
                centre_wait=str(wait),
                all_moving_upper=str(dt * moving_factor),
            )
        )
    return dict(
        compatible_rate_domain="every nonnegative H in the constant-curvature comparison",
        actual_raw_stamps=3 * len(marks),
        unsurveyed_remote_proper_gain=str(gain),
        radial_coordinate_speed_over_c=str(speed),
        adjacent_controls=rows,
    )


def training_gain(central, remote):
    # Earlier two reciprocal midpoint brackets from the four-hand calibration.
    # An independent *reconstruction assumption* makes their elapsed midpoint
    # difference a remote proper interval. Keep its bounded gain separate.
    m0 = (central[0] + central[2]) / 2
    m6 = (central[6] + central[8]) / 2
    gain = (m6 - m0) / (remote[7] - remote[1])
    assert gain.a > 0
    return gain


def compare(record, duty, copies, calibrate):
    (route,) = [r for r in record["routes"] if r["slot"] == 0]
    marks = route["challenges"]
    central = [
        radar.phase(x, duty)
        for x in unwrap_clicks(record["hand_clicks"][duty - 1], copies)
    ]
    remote = [
        radar.phase(x, 1) for x in unwrap_clicks(record["remote_hand_clicks"], copies)
    ]
    samples = [(central[s], central[r]) for s, _, r in marks]
    gain = training_gain(central, remote) if calibrate else iv.mpf(1)
    rows = []
    for i, j in combinations(range(len(marks)), 2):
        measured = gain * (remote[marks[j][1]] - remote[marks[i][1]])
        result = threshold(samples[i], samples[j], measured)
        rows.append(dict(echoes=[i + 1, j + 1], **result))
    first_last = next(r for r in rows if r["echoes"] == [1, 7])
    tightest = min(rows, key=lambda x: x["first_excluded_grid_rate"])
    result = dict(
        midpoint_calibrated_gain=radar.bounds(gain) if calibrate else [1, 1],
        first_last=first_last,
        tightest_pair=tightest,
        all_pairs=rows,
    )
    if not calibrate:
        result["uniform_geodesic_family"] = uniform_witness(central, remote, marks)
        result["without_independent_gain"] = uncalibrated_gain(central, remote, marks)
        result["joint_free_motion_witnesses"] = [
            free_witness(central, remote, marks, iv.mpf(h)) for h in ("0", "0.003")
        ]
    return result


def reporting_delay(record, copies):
    control = radar.reporting_control(record, copies)
    central = [
        radar.phase(x, 2) for x in unwrap_clicks(record["hand_clicks"][1], copies)
    ]
    remote = [
        radar.phase(x, 1) for x in unwrap_clicks(record["remote_hand_clicks"], copies)
    ]
    first, last = control["receipts"][0], control["receipts"][-1]
    elapsed = remote[last["heard"]] - remote[first["heard"]]
    rows = {}
    for key in ("ordinary_return", "deferred_return"):
        initial = (central[first["launch"]], central[first[key]])
        final = (central[last["launch"]], central[last[key]])
        rows[key] = threshold(initial, final, elapsed)
        candidate = upper(initial, final, iv.mpf("0.05"))
        rows[key]["H_0p05_maximum"] = radar.bounds(candidate)
        rows[key]["H_0p05_excludes_remote"] = candidate.b < elapsed.a
    assert not rows["ordinary_return"]["H_0p05_excludes_remote"]
    assert rows["deferred_return"]["H_0p05_excludes_remote"]
    return dict(
        beacon_read_versions=[first["heard"], last["heard"]],
        ordinary_returns=[first["ordinary_return"], last["ordinary_return"]],
        deferred_returns=[first["deferred_return"], last["deferred_return"]],
        first_last=rows,
    )


def controls():
    # Equal radii at the endpoints; choose clock units H=1. The clock can
    # follow the connecting geodesic or remain at constant supported radius.
    log_two = iv.log(2)
    first = (iv.mpf(0), 2 * log_two)
    last = (4 * log_two, 6 * log_two)
    curved = maximum(first, last, iv.mpf(1))
    flat = maximum(first, last, iv.mpf(0))
    supported = 4 * log_two * iv.mpf(4) / 5
    assert radar.overlaps(curved, 2 * asinh(iv.mpf(3) / 2))
    assert supported.b < curved.a and curved.b < flat.a
    return dict(
        synthetic=True,
        H=1,
        radius="log(2)",
        central_midpoint_elapsed="4 log(2)",
        exact_free_elapsed="2 asinh(3/2)",
        free=radar.bounds(curved),
        supported=radar.bounds(supported),
        flat_free=radar.bounds(flat),
    )


def run():
    raw = radar.SOURCE.read_bytes()
    assert sha256(raw).hexdigest() == radar.SOURCE_SHA
    data = json.loads(raw)
    assert data["joint_confidence"] == 0.99 and data["phase_error_radians"] < float(
        EPS.a
    )
    rows = {}
    for level, record in data["runs"].items():
        panels = {}
        for duty in (1, 2):
            panels[str(duty)] = {
                "matched_proper_gains": compare(
                    record, duty, data["clock_trials_per_quadrature"], False
                )
            }
            if level == "level202-r3000" and duty == 2:
                panels[str(duty)]["early_reciprocal_bracket_gains"] = compare(
                    record, duty, data["clock_trials_per_quadrature"], True
                )
        (route,) = [r for r in record["routes"] if r["slot"] == 0]
        rows[level] = dict(
            receiver=record["receiver"],
            beacon=route["beacon"],
            manifest_sha256=record["manifest_sha256"],
            native_launch_read_return=route["challenges"],
            panels=panels,
        )
    return dict(
        release=data["release"],
        clock_receipt_sha256=radar.SOURCE_SHA,
        joint_coverage=0.99,
        rate_grid=0.00001,
        register=rows,
        level202_reporting_delay=reporting_delay(
            data["runs"]["level202-r3000"], data["clock_trials_per_quadrature"]
        ),
        geometric_controls=controls(),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    p.add_argument("--archive", type=Path)
    args = p.parse_args()
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    if args.archive:
        from ..comoving_echo.measure import measure as acquire

        if acquire(args.archive) != json.loads(radar.SOURCE.read_bytes()):
            raise SystemExit("Different enrolled materials, markers or clock-counts")
    output = json.dumps(run(), indent=2) + "\n"
    if args.write:
        OUT.write_text(output)
    elif OUT.read_text() != output:
        raise SystemExit("Clock, radar or control comparisons changed")
    print(
        "Verified the remote proper-time bounds and two joint free geodesics on both levels."
    )
