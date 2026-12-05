"""Infer a finite-distance sighting and clock shift from a ring of dust echoes."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import floor, inf, nextafter, pi
from pathlib import Path

from mpmath.ctx_iv import MPIntervalContext

from tools.strict_json import loads
from model.candidate_laws.interval_echo_published_records.spherical_dust.body import gravitational_mass
from ...receipts import matches
from ...row_26.four_routes import dust_light


HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "angular-radar.json"
STEP = Q(1, 1024)  # independently booked central angular increment in radians
TICK = Q(1, 2**24)
SIGHT_UNIT = Q(1, 2**24)
IV = MPIntervalContext()
IV.dps = 35


def ivq(value):
    value = Q(value)
    return IV.mpf(value.numerator) / value.denominator


def endpoints(interval):
    return [nextafter(float(interval.a), -inf), nextafter(float(interval.b), inf)]


def interval(bounds):
    lo, hi = (ivq(x) if isinstance(x, Q) else IV.mpf(x) for x in bounds)
    return IV.mpf([lo.a, hi.b])


def slowness_counts(counts):
    """Enclose one half of the central angular derivative of return time."""
    left, middle, right = counts
    if any(type(n) is not int or n < 0 for n in counts):
        raise ValueError("An elapsed echo count must be a nonnegative integer")
    # One count for the starting phase of an elapsed reading and one for the
    # simulation's clock integration. Two independently recorded ends enter a secant.
    lower = Q(right - middle - 4) * TICK / (2 * STEP)
    upper = Q(middle - left + 4) * TICK / (2 * STEP)
    if lower <= 0 or lower > upper:
        raise ValueError("Echo counts exclude the direct, concave, increasing branch")
    return interval([lower, upper])


def closest_bounds(q, y):
    """Enclose the outer root for r_min/R at a given sine of the local bearing."""
    lo, hi = Q(1, 3), Q(1)

    def poly(x):
        return (1 - 2*q) * x**3 - y*y * (x - 2*q)

    if not (0 <= q <= Q(1, 32) and 6*q < lo and poly(lo) < 0 < poly(hi)):
        raise ValueError("The angular aperture is outside the enrolled exterior rays")
    for _ in range(45):
        mid = (lo + hi) / 2
        if poly(mid) < 0:
            lo = mid
        else:
            hi = mid
    return interval([lo, hi])


def separation_bounds(q, y, panels=384):
    """Bound the physical angle at fixed compactness and local sighting."""
    x = closest_bounds(q, Q(y))
    a = 2 * ivq(q) / x
    end = IV.sqrt(1 - x)

    def ordinate(i):
        u = 1 - (1 - x) * ivq(Q(i, panels)**2)
        return 1 / IV.sqrt(1 + u - a * (1 + u + u*u))

    # With r_min > 6 mu the ordinate increases on [0,1]. Adjacent rectangle
    # sums bound the integral, including turning-point and arithmetic uncertainty.
    interior = sum(ordinate(i) for i in range(1, panels))
    left = 4 * end * (ordinate(0) + interior) / panels
    right = 4 * end * (interior + ordinate(panels)) / panels
    return interval([left.a, right.b])


def compactness_bounds(sine):
    """Invert the ordered exterior rays on a declared compactness grid."""
    low, high = endpoints(sine)
    # The separately booked 120 degree center uses binary64 at acquisition.
    target = interval([nextafter(dust_light.BEACON_ANGLE, -inf),
                       nextafter(dust_light.BEACON_ANGLE, inf)])

    def lower(i):
        return separation_bounds(Q(i, 1024), low).b < target.a

    def upper(i):
        return separation_bounds(Q(i, 1024), high).a > target.b

    if not lower(0) or not upper(32):
        raise ValueError("Timed sightings do not bracket a positive exterior source")
    # Locate the outside endpoints separately so quadrature uncertainty widens
    # the result even when a grid point cannot be distinguished.
    a, b = 0, 32
    while b - a > 1:
        i = (a + b) // 2
        if lower(i):
            a = i
        else:
            b = i
    left = a
    a, b = 0, 32
    while b - a > 1:
        i = (a + b) // 2
        if upper(i):
            b = i
        else:
            a = i
    return interval([Q(left, 1024), Q(b, 1024)])


def acquire(mu, center):
    """The first beacon timestamps each echo; sight the central reflector once."""
    rays = [dust_light.ray(mu, center + offset * float(STEP)) for offset in (-1, 0, 1)]
    return {
        "return_counts": [floor(ray["round_trip_proper_time"] / float(TICK)) for ray in rays],
        "center_sight_count": floor(rays[1]["static_local_bearing"] / float(SIGHT_UNIT)),
    }


def sight_bounds(count):
    # A sight-bin width on each side also covers the independent angular solver check.
    if type(count) is not int:
        raise ValueError("A local sight count must be an integer")
    sight = interval([(count - 1) * SIGHT_UNIT, (count + 2) * SIGHT_UNIT])
    if not (0 < sight.a and sight.b < IV.pi / 2):
        raise ValueError("The reflecting beacon must have an acute local sighting")
    return sight


def survey(calibration, held_returns):
    """This inverse reader takes no mass, metric radius or held sighting."""
    radius = slowness_counts(calibration["return_counts"]) / IV.sin(
        sight_bounds(calibration["center_sight_count"]))
    sine = slowness_counts(held_returns) / radius
    if not (0 < sine.a and sine.b < 1):
        raise ValueError("Calibrated angular echoes exclude an acute bearing")
    # atan2 is available for interval arguments across mpmath versions.
    psi = IV.atan2(sine, IV.sqrt(1 - sine*sine))
    bend = 2 * psi - IV.pi / 3
    return radius, sine, psi, bend


def experiment():
    raw = (dust_light.DUST / "exterior_reader.json").read_bytes()
    source = loads(raw.decode("utf-8"))
    masses = {name: gravitational_mass(sum(map(Q, counts)))
              for name, counts in source["ordinary_and_collar_counts"].items()}
    # The collar-blind action uses ordinary stock on the held preparation.
    collar_blind = gravitational_mass(source["ordinary_and_collar_counts"]["held"][0])
    preparations = {"blank": masses["blank"], "held": masses["held"], "collar_blind": collar_blind}
    observations, inversions = {}, {}
    for name, mass in preparations.items():
        calibration = acquire(float(mass), pi / 2)
        target = acquire(float(mass), dust_light.BEACON_ANGLE)
        radius, sine, psi, bend = survey(calibration, target["return_counts"])
        sight = sight_bounds(target["center_sight_count"])
        if not (psi.a < sight.a and sight.b < psi.b and dust_light.RADIUS in radius):
            raise ValueError("The held sight or the independently booked ring misses its prediction")
        observations[name] = {"90_degree": calibration, "120_degree": target}
        inversion = {"radius": endpoints(radius), "target_bearing_radians": endpoints(psi),
                     "finite_distance_bend_radians": endpoints(bend)}
        if name == "held":
            compactness = compactness_bounds(sine)
            mu = compactness * radius
            ri, ro = source["areal_radii"]
            # Evaluate the monotone clock ratio at opposite endpoints separately.
            def clock_at(value):
                return IV.sqrt((1 - 2*value/ri) / (1 - 2*value/ro))

            redshift = interval([clock_at(mu.b).a, clock_at(mu.a).b])
            hands = source["readouts"]["held"]
            em, rec = (hands[key] for key in ("emitted_inner_ticks", "received_outer_ticks"))
            ratio = interval([em[1] - em[0] - 2, em[1] - em[0] + 2]) / interval(
                [rec[1] - rec[0] - 2, rec[1] - rec[0] + 2])
            if not (redshift.a < ratio.a and ratio.b < redshift.b and ivq(collar_blind).b < mu.a):
                raise ValueError("Optical mass fails the blind-action or independent clock comparison")
            inversion.update(compactness=endpoints(compactness), geometric_mass=endpoints(mu),
                             predicted_inner_to_outer_frequency=endpoints(redshift),
                             recorded_inner_to_outer_frequency=endpoints(ratio))
        inversions[name] = inversion
    empty, held, blind = (inversions[k]["finite_distance_bend_radians"]
                          for k in ("blank", "held", "collar_blind"))
    if not (empty[0] < 0 < empty[1] < blind[0] < blind[1] < held[0]):
        raise ValueError("Angular echoes fail to distinguish the enrolled source switches")
    ticks = {k: v["120_degree"]["return_counts"][1] for k, v in observations.items()}
    excess = {k: endpoints(interval([n-ticks["blank"]-4, n-ticks["blank"]+4])*ivq(TICK))
              for k, n in ticks.items() if k != "blank"}
    return {"source_sha256": sha256(raw).hexdigest(), "tick": str(TICK), "sight_unit": str(SIGHT_UNIT),
            "aperture_radians": str(STEP), "ring_records": observations, "inferences": inversions,
            "excess_return_over_blank": excess}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = experiment()
    if args.write:
        RECEIPT.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n",
                           encoding="utf-8", newline="\n")
    elif not matches(RECEIPT, result):
        raise ValueError("Angular radar receipt differs from replay")
    print("Verified angular radar counts, held bearing, optical mass and two-radius clock comparison.")
