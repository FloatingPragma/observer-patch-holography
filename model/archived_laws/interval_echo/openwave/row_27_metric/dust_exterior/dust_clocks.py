"""Timestamp two off-axis light marks at static beacons of the spherical-dust comparison."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
from math import asin, ceil, floor, hypot, sqrt
from pathlib import Path

from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq

from model.candidate_laws.interval_echo_published_records.spherical_dust import exterior_reader
from model.candidate_laws.interval_echo_published_records.spherical_dust.body import gravitational_mass
from model.candidate_laws.reciprocal_seam.openwave.receipts import matches
from model.candidate_laws.reciprocal_seam.openwave.row_26.four_routes import dust_light


HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "dust-clocks.json"
ANGLE = dust_light.BEACON_ANGLE
OUTER = dust_light.RADIUS
INNER = 8.
# Group the registered stationary clock's fine ticks into reproducible bins.
BIN = (1 << 24) * exterior_reader.TICK
ORIGINS = (3 / 16, -5 / 16)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def leg(radius, closest, mu):
    """Static optical quadrature with arbitrary areal endpoints."""
    u0 = 2 * mu / closest
    end = sqrt(1 - closest / radius)

    def angle(w):
        u = 1 - w * w
        return 2 / sqrt(1 + u - u0 * (1 + u + u*u))

    def time(w):
        u = 1 - w * w
        return angle(w) * closest * sqrt(1 - u0) / (u*u * (1 - u0*u))

    return tuple(quad(f, 0, end, epsabs=1e-12, epsrel=1e-12)[0] for f in (angle, time))


def aim(start, end, mu):
    # Choose the weak-field ray with one radial turning point joining these
    # two marked beacons. The supplied surveyed opening is independent of clocks.
    closest = brentq(lambda r: leg(start, r, mu)[0] + leg(end, r, mu)[0] - ANGLE,
                     3., min(start, end), xtol=2e-13)
    impact = closest / sqrt(1 - 2*mu/closest)
    static_time = leg(start, closest, mu)[1] + leg(end, closest, mu)[1]
    # The canonical carrier and static chart differ by a radial time offset.
    offset = quad(lambda r: exterior_reader.velocity(mu, r) / (1 - 2*mu/r), start, end)[0]
    return impact, static_time - offset


def fly(mu, start, end, impact, energy, launch, reverse):
    """Advance the spherical carrier Hamiltonian from this actual emission event."""
    velocity = exterior_reader.velocity
    v = velocity(mu, start)
    initial_angle, target = (ANGLE, 0.) if reverse else (0., ANGLE)
    ell = (-1 if reverse else 1) * energy * impact
    f = 1 - v*v
    p0 = (-v*energy - sqrt(energy*energy - f*(ell/start)**2)) / f

    def motion(t, state):
        r, p, _ = state
        v = velocity(mu, r)
        local_norm = hypot(p, ell/r)
        return (v + p/local_norm, v*p/(2*r) + ell**2/(local_norm*r**3),
                ell/(local_norm*r*r))

    def arrived(t, state):
        return state[0] - end

    arrived.direction = 1  # Read the outgoing leg, after closest approach.
    arrived.terminal = True
    out = solve_ivp(motion, (launch, launch+70), (start, p0, initial_angle), events=arrived,
                    method="DOP853", rtol=2e-12, atol=1e-13, max_step=.5)
    require(out.success and len(out.t_events[0]) == 1, "The outgoing ray missed its receiver")
    r, p, phi = out.y_events[0][0]
    require(abs(phi - target) < 1e-9, "Ray reached the wrong angular marker")
    measured_energy = velocity(mu, end)*p + hypot(p, ell/r)
    _, rate_in = exterior_reader.stationary(start, mu)
    _, rate_out = exterior_reader.stationary(end, mu)
    # Frequencies of the wave covector on each static observer's unit tangent.
    spectral = (measured_energy/rate_out) / ((v*p0 + hypot(p0, ell/start))/rate_in)
    bearing = asin(abs(ell)*rate_out / (r*measured_energy))
    return float(out.t_events[0][0]), spectral, bearing


def bounded_ratio(emitter, receiver):
    # Rounding two independent stationary clock stamps costs at most one bin
    # per interval. Enlarge both by the cross-checked integration tolerance.
    emitted = (emitter[1] - emitter[0]) * BIN
    received = (receiver[1] - receiver[0]) * BIN
    radius = BIN + exterior_reader.TICK + 2e-8
    require(min(emitted, received) > radius, "Clock marks are unresolved")
    lo = (emitted - radius) / (received + radius)
    hi = (emitted + radius) / (received - radius)
    return [floor(lo * 1e9) / 1e9, ceil(hi * 1e9) / 1e9]


def stamp(proper):
    fine_ticks = round(proper / exterior_reader.TICK)
    return round(Fraction(fine_ticks, 1 << 24))


def two_marks(mu, start, end, reverse=False):
    role = int(reverse)
    emitted, received, spectral, bearings = [], [], [], []
    _, sender = exterior_reader.stationary(start, mu)
    _, receiver = exterior_reader.stationary(end, mu)
    impact, duration = aim(start, end, mu)
    # Each sender releases two independently propagated rays on its own
    # clock. Different momenta and periods exercise stationarity and reversal.
    marks = (1/2, 7/4) if not reverse else (3/4, 5/2)
    for proper, energy in zip(marks, (1.0, 1.375), strict=True):
        launch = (proper - ORIGINS[role]) / sender
        arrival, frequency, bearing = fly(mu, start, end, impact, energy, launch, reverse)
        require(abs((arrival - launch) - duration) < 1e-8, "Independent flight-time check failed")
        emitted.append(stamp(ORIGINS[role] + launch*sender))
        received.append(stamp(ORIGINS[1-role] + arrival*receiver))
        spectral.append(frequency)
        bearings.append(bearing)
    interval = bounded_ratio(emitted, received)
    require(all(interval[0] <= f <= interval[1] for f in spectral), "Covector and timing disagree")
    require(max(bearings) - min(bearings) < 1e-10, "The second mark changed ray direction")
    return {"radii": [start, end], "emitted_bins": emitted, "received_bins": received,
            "frequency_ratio_interval": interval, "covector_ratios": [round(f, 10) for f in spectral],
            "receiver_bearing_radians": round(bearings[0], 10)}


def run():
    path = exterior_reader.HERE / "exterior_reader.json"
    raw = path.read_bytes().replace(b"\r\n", b"\n")
    old = json.loads(raw)
    counts = exterior_reader.source_counts()
    require({k: list(map(str, v)) for k, v in counts.items()} == old["ordinary_and_collar_counts"],
            "Spherical-dust source lottery differs")
    mu_prediction = old["held_forecasts_from_ordinary"]["mu_from_clock_spacing"]["mu"]
    results = {}
    for name in ("blank", "ordinary", "held"):
        mu = float(gravitational_mass(sum(counts[name], Fraction())))
        sample = {}
        for case, (a, b) in {"equal": (OUTER, OUTER), "unequal": (INNER, OUTER)}.items():
            forward = two_marks(mu, a, b)
            reverse = two_marks(mu, b, a, reverse=True)
            bounds = [forward["frequency_ratio_interval"], reverse["frequency_ratio_interval"]]
            require(bounds[0][0]*bounds[1][0] <= 1 <= bounds[0][1]*bounds[1][1],
                    "Reciprocal frequency intervals disagree")
            if case == "equal":
                require(all(lo <= 1 <= hi for lo, hi in bounds), "Equal-radius clock shift")
                # The equal-radius sender records both proper legs at the same
                # radius. Cross-check this return and both local ray bearings.
                baseline = dust_light.ray(mu)
                for reading in (forward, reverse):
                    require(abs(reading["receiver_bearing_radians"] - baseline["static_local_bearing"]) < 1e-9,
                            "Receiver bearing differs from the original off-axis control")
                legs = 0.
                for which, reading in enumerate((forward, reverse)):
                    delta = (reading["received_bins"][0] - reading["emitted_bins"][0]) * BIN
                    legs += delta - ORIGINS[1-which] + ORIGINS[which]
                require(abs(legs - baseline["round_trip_proper_time"]) <= 2*BIN,
                        "Reciprocal legs disagree with the original proper return")
            if name == "held":
                predicted = sqrt((1 - 2*mu_prediction/a) / (1 - 2*mu_prediction/b))
                for (lo, hi), value in zip(bounds, (predicted, 1/predicted), strict=True):
                    require(lo <= value <= hi, "Ordinary-clock calibration missed the held counts")
            sample[case] = {"forward": forward, "reverse": reverse}
        results[name] = sample
    require(results["held"]["unequal"]["forward"]["frequency_ratio_interval"][1] <
            results["ordinary"]["unequal"]["forward"]["frequency_ratio_interval"][0] < 1,
            "Unequal-radius acquisition did not resolve the held shift")
    return {"source": "Interval Echo with published records, spherical dust exterior",
            "source_receipt_sha256_lf": sha256(raw).hexdigest(),
            "fine_ticks_per_clock_bin": 1 << 24, "clock_bin": BIN,
            "beacon_separation_radians": round(ANGLE, 12),
            "held_mass_length_from_ordinary_clock": round(mu_prediction, 12),
            "emission_covector_energies": [1., 1.375], "readings": results}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    result = run()
    if args.write:
        RECEIPT.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    elif not matches(RECEIPT, result):
        raise SystemExit("Dust clock acquisition differs")
    print("Verified reciprocal off-axis two-mark dust clock acquisition.")
