"""Read areas and bracket equal annular volumes using static spherical observer records."""

import argparse
from copy import deepcopy
from fractions import Fraction
from hashlib import sha256
import json
from math import ceil, floor, inf, log1p, nextafter, sqrt
from pathlib import Path

from mpmath.ctx_iv import MPIntervalContext
from scipy.integrate import quad
from scipy.optimize import brentq

from model.candidate_laws.interval_echo.openwave.row_27_metric.dust_exterior import dust_clocks as clocks
from model.candidate_laws.interval_echo_published_records.spherical_dust import exterior_reader as carrier
from model.candidate_laws.interval_echo_published_records.spherical_dust.body import gravitational_mass
from model.candidate_laws.reciprocal_seam.openwave.receipts import matches

HERE = Path(__file__).resolve().parent
ARCHIVE_HASH = "7169a7ba0f3915eed044712c37106a2d733cff920f1493128862335a99b7499f"
INNER = 8
TARGET = Fraction(12**3 - INNER**3, 3)  # V / (4 pi), in units of the registered ruler
iv = MPIntervalContext()
iv.dps = 45


def interval(lo, hi=None):
    return iv.mpf([str(lo), str(lo if hi is None else hi)])


def report(value):
    """Round outwards at eight decimal places, including float conversion."""
    scale = 10**8
    lo = Fraction(nextafter(float(value.a), -inf))
    hi = Fraction(nextafter(float(value.b), inf))
    return [floor(lo * scale) / scale, ceil(hi * scale) / scale]


def spacing(bins):
    a, b = bins
    if not all(type(x) is int for x in bins) or b <= a + 2:
        raise ValueError("The two marks must be resolved on their local clock")
    return interval(b - a - 2, b - a + 2)


def transfer(pair):
    rates, sines = {}, {}
    for direction, record in pair.items():
        emitted = spacing(record["emitted_bins"])
        received = spacing(record["received_bins"])
        rates[direction] = received / emitted if direction == "forward" else emitted / received
        bearing = interval(record["receiver_bearing_radians"]) + interval("-1e-8", "1e-8")
        if bearing.a <= 0 or bearing.b >= iv.pi.a/2:
            raise ValueError("The ray must have a resolved interior acute bearing")
        sines[direction] = iv.sin(bearing)
    lo = max(rates["forward"].a, rates["reverse"].a)
    hi = min(rates["forward"].b, rates["reverse"].b)
    if lo > hi:
        raise ValueError("The local clock comparisons fail reciprocity")
    lapse = iv.mpf([lo, hi])  # rate of outer clock relative to inner clock
    area_ratio = (lapse * sines["reverse"] / sines["forward"])**2
    return lapse, area_ratio


def visible(record):
    return {key: record[key] for key in ("emitted_bins", "received_bins", "receiver_bearing_radians")}


def archive_checks(archive):
    predictions = {}
    for arm, cases in archive["readings"].items():
        predictions[arm] = {}
        for case, directions in cases.items():
            pair = {name: visible(record) for name, record in directions.items()}
            _, area = transfer(pair)
            inner, outer = directions["forward"]["radii"]  # opened only after the reconstruction
            assert (outer / inner)**2 in area
            predictions[arm][case] = report(area)
    held = archive["readings"]["held"]["unequal"]
    mixed = {name: visible(record) for name, record in held.items()}
    mixed["reverse"]["receiver_bearing_radians"] = archive["readings"]["blank"]["unequal"]["reverse"]["receiver_bearing_radians"]
    _, wrong_area = transfer(mixed)
    assert 2.25 not in wrong_area
    return {"archived_area_ratios": predictions, "wrong_source_inner_bearing": report(wrong_area)}


def radial_echo(mu, radius, epoch):
    """Inner clock emits and receives the radial pulse reflected on the surveyed shell."""
    _, rate = carrier.stationary(INNER, mu)
    forward, p = carrier.light(mu, INNER, radius, 1., 32)
    v = carrier.velocity(mu, radius)
    returned, _ = carrier.light(mu, radius, INNER, -p*(1+v)/(1-v), 32, launch_time=forward)
    # Independent static optical quadrature for the full propagation sum.
    exact = 2*(radius-INNER + 2*mu*log1p((radius-INNER)/(INNER-2*mu))) * rate
    if abs(returned * rate - exact) > 1e-8:
        raise ArithmeticError("Radial flight exceeded its registered clock allowance")
    return [clocks.stamp(epoch), clocks.stamp(epoch + returned * rate)]


def acquire(mu, radii):
    markers = []
    for index, radius in enumerate(radii):
        forward = clocks.two_marks(mu, INNER, radius)
        reverse = clocks.two_marks(mu, radius, INNER, reverse=True)
        markers.append(dict(station=index + 1, radial_bins=radial_echo(mu, radius, 1 + index / 16),
                            forward=visible(forward), reverse=visible(reverse)))
    return markers


def enclose_volume(markers):
    """The only inputs from the experiment are the clocks, bearings and station order."""
    area0 = interval(INNER**2)
    prev_h, prev_x, prev_width, last_h = area0, interval(0), None, None
    lower = upper = interval(0)
    shells = []
    for row in markers:
        x = spacing(row["radial_bins"]) * clocks.BIN / 2
        lapse, area_ratio = transfer({d: row[d] for d in ("forward", "reverse")})
        area = area0 * area_ratio  # A / (4 pi)
        h = area * lapse
        width = x - prev_x
        if width.a <= 0 or h.a < prev_h.b:
            raise ValueError("The surveyed shells must resolve their positive ordering")
        # Convex H has an upper secant here and a lower supporting extrapolation
        # from the previous secant. Monotonicity supplies the first lower slope.
        slope = interval(0) if prev_width is None else (prev_h - last_h) / prev_width
        lower += width * prev_h + slope * width**2 / 2
        upper += width * (prev_h + h) / 2
        shells.append((row["station"], area, iv.mpf([lower.a, upper.b])))
        last_h, prev_h, prev_x, prev_width = prev_h, h, x, width
    target = iv.mpf(TARGET.numerator) / TARGET.denominator
    below = [s for s in shells if s[2].b < target.a]
    above = [s for s in shells if s[2].a > target.b]
    if not below or not above:
        raise ValueError("Both sides of the target volume must be observed")
    left, right = below[-1], above[0]
    return dict(bracketing_stations=[left[0], right[0]],
                lower_rim_volume_over_4pi=report(left[2]), upper_rim_volume_over_4pi=report(right[2]),
                fixed_volume_area_over_4pi=report(iv.mpf([left[1].a, right[1].b])))


def clock_controls(markers, decoded):
    shifted = deepcopy(markers)
    for record in shifted:
        offset = 137 * record["station"]
        for bins, origin in ((record["radial_bins"], -53),
                             (record["forward"]["emitted_bins"], -53),
                             (record["forward"]["received_bins"], offset),
                             (record["reverse"]["emitted_bins"], offset),
                             (record["reverse"]["received_bins"], -53)):
            bins[:] = [stamp + origin for stamp in bins]
    assert enclose_volume(shifted) == decoded
    shifted[1]["radial_bins"] = shifted[0]["radial_bins"]
    try:
        enclose_volume(shifted)
    except ValueError as error:
        if "positive ordering" not in str(error):
            raise
    else:
        raise AssertionError("An unresolved radial strip passed")


def run():
    raw = clocks.RECEIPT.read_bytes().replace(b"\r\n", b"\n")
    if sha256(raw).hexdigest() != ARCHIVE_HASH:
        raise ValueError("The pinned dust clock archive changed")
    # One common coarse layout and one common fine sweep over the target rim.
    radii = [INNER + i/4 for i in range(1, 16)] + [11.94 + i/200 for i in range(17)]
    subset = {1, 3, 5, 7, 9, 11, 13, 19, 22, 23, 26, 27, 32}
    arms = {}
    for arm, counts in carrier.source_counts().items():
        mu = float(gravitational_mass(sum(counts, Fraction())))
        markers = acquire(mu, radii)
        decoded = enclose_volume(markers)
        clock_controls(markers, decoded)
        reduced = enclose_volume([m for m in markers if m["station"] in subset])
        # Open the independently known fixture geometry after decoding the clock record.
        def proper_volume(r):
            return quad(lambda s: s**2 / sqrt(1-2*mu/s), INNER, r)[0]
        true_radius = brentq(lambda r: proper_volume(r) - float(TARGET), 11.9, 12.1)
        lo, hi = decoded["fixed_volume_area_over_4pi"]
        assert lo <= true_radius**2 <= hi
        assert reduced["fixed_volume_area_over_4pi"][0] <= true_radius**2 <= reduced["fixed_volume_area_over_4pi"][1]
        arms[arm] = dict(records=markers, **decoded, reduced_survey=reduced,
                         fixture_check_area_over_4pi=round(true_radius**2, 9))
    areas = [arms[name]["fixed_volume_area_over_4pi"] for name in ("held", "ordinary", "blank")]
    reduced_areas = [arms[name]["reduced_survey"]["fixed_volume_area_over_4pi"] for name in ("held", "ordinary", "blank")]
    for bounds in (areas, reduced_areas):
        assert bounds[0][1] < bounds[1][0] and bounds[1][1] < bounds[2][0]
    return dict(construction="Interval Echo with published records, spherical dust exterior",
                input_sha256_lf=ARCHIVE_HASH, inner_areal_radius_standard=INNER,
                target_annular_proper_volume_over_4pi=str(TARGET), clock_bin=clocks.BIN,
                reduced_station_labels=sorted(subset), independent_clock_origins_tested=True,
                unresolved_radial_strip_rejected=True, **archive_checks(json.loads(raw)), arms=arms)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without optimization so that the scientific checks execute")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    path = HERE / "readings.json"
    result = run()
    if args.verify:
        if not matches(path, result):
            raise SystemExit("Annular survey differs from the published receipt")
    else:
        path.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    for arm, evidence in result["arms"].items():
        print(arm, evidence["bracketing_stations"], evidence["fixed_volume_area_over_4pi"])
