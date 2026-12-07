"""Compare clock and release records at the same two stations, with no radial fit."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import hypot, isqrt, sqrt
from pathlib import Path

from scipy.integrate import solve_ivp

from model.candidate_laws.interval_echo_published_records.spherical_dust.body import gravitational_mass
from model.candidate_laws.interval_echo_published_records.spherical_dust.exterior_reader import (
    light, source_counts, stationary, velocity,
)

HERE = Path(__file__).resolve().parent
ROW = HERE.parents[1]
TICK = 10**-12
H = 2**-15


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def clock_ratio(record):
    """B emits at rest, A receives at rest. A then releases the tag toward B."""
    emitted = record["emitted"]
    received = record["received"][1] - record["received"][0]
    # The registered source clock bins allow two ticks on each elapsed interval.
    low = Q(emitted - 2, received + 2)
    high = Q(emitted + 2, received - 2)
    return low, high


def reflected_speed(emitted, received):
    e = emitted[1] - emitted[0]
    r = received[1] - received[0]
    if min(e, r) <= 2:
        raise ValueError("Unresolved marked light intervals")
    return [float(Q((e-2)-(r+2), (e-2)+(r+2))), float(Q((e+2)-(r-2), (e+2)+(r-2)))]


def flat_recoil(mass):
    # Independent source-free calibration. Impart a supplied momentum in the
    # local frame and time two returns from the freely approaching reflector.
    p = Q(3, 4)
    speed = float(p) / hypot(mass, float(p))
    event_times = (0., 1.)
    distances = (2., 2. - speed)
    emitted = [round((t-x)/TICK) for t, x in zip(event_times, distances)]
    received = [round((t+x)/TICK) for t, x in zip(event_times, distances)]
    lo, hi = reflected_speed(emitted, received)
    mass_bounds = [float(p) * sqrt(1-v*v) / v for v in (hi, lo)]
    if not mass_bounds[0] <= mass <= mass_bounds[1]:
        raise ValueError("Flat impulse and echo calibration disagree")
    return dict(kick=str(p), emitted=emitted, received=received, mass_bounds=mass_bounds)


def drop(mu, mass, extra_potential, step):
    # Original dust Hamiltonian H=v(r)p+sqrt(m²+p²). The control adds
    # epsilon*m*mu/r to the probe Hamiltonian only. It preserves the flat
    # recoil calibration and leaves all stationary signal clocks unchanged.
    inner, outer = 2., 4.
    p0, _ = stationary(outer, mu, mass)
    _, clock_rate = stationary(inner, mu)
    def motion(t, state):
        radius, p = state
        v = velocity(mu, radius)
        return v + p/hypot(mass, p), v*p/(2*radius) + extra_potential*mass*mu/radius**2

    def passage(t, state):
        return state[0] - inner
    passage.terminal = True
    passage.direction = -1
    sol = solve_ivp(motion, (0., 120.), (outer, p0), events=passage, dense_output=True,
                    method="DOP853", max_step=step, atol=1e-14, rtol=3e-13)
    if not sol.success or len(sol.t_events[0]) != 1:
        raise ValueError("The tag did not reach B")
    crossing = sol.t_events[0][0]
    emitted, received = [], []
    for dt in (-H, -H/2):
        radius = float(sol.sol(crossing+dt)[0])
        if not inner < radius < outer:
            raise ValueError("Reflection should be before passage")
        outbound, _ = light(mu, inner, radius, 1., 8)
        inbound, _ = light(mu, radius, inner, -1., 8)
        # Re-zero B's clock at the passage. Both recorded marks use only B.
        emitted.append(round(clock_rate * (dt - outbound) / TICK))
        received.append(round(clock_rate * (dt + inbound) / TICK))
    lo, hi = reflected_speed(emitted, received)
    return dict(emitted=emitted, received=received, echo_speed_bounds=[lo, hi],
                crossing_speed_bounds=[lo - 2*H, hi + 2*H])


def check_fixture_integral(mu, epsilon, observed):
    """Audit numerical flight with the analytic energy integral after the echo reading."""
    inner, outer = 2, 4
    fa, fb = (1 - 2*mu/r for r in (outer, inner))
    scale = 10**18
    floor = isqrt(fa.numerator * scale**2 // fa.denominator)
    shift = Q(epsilon)*mu*(Q(1, outer)-Q(1, inner))
    squared = [1 - fb/(Q(floor+j, scale)+shift)**2 for j in (0, 1)]
    lo, hi = (Q(str(x)) for x in observed)
    if not 0 < lo**2 <= squared[0] <= squared[1] <= hi**2:
        raise ValueError("Reflected-speed enclosure misses the exact dust crossing")
    return round(sqrt(float(squared[0])), 12)


def dust_panel(dust):
    # Matter inputs are counted on the existing dust construction. They do
    # not enter the independent forecast, which uses only two clock intervals.
    counts = source_counts()
    rows = []
    for arm in dust["positive_controls"]:
        label = arm["arm"]
        mu = gravitational_mass(sum(counts[label]))
        if not 0 < mu <= .2:
            raise ValueError("Source exceeds registered finite-window bound")
        record = arm["calibration"][0]
        zlow, zhigh = clock_ratio(record)
        forecast = [sqrt(float(1-zhigh**2)), sqrt(float(1-zlow**2))]
        rows_for_arm = []
        for mass, epsilon in ((1, 0), (3, 0), (3, .25)):
            run = drop(float(mu), mass, epsilon, .5)
            refined = drop(float(mu), mass, epsilon, .25)
            if any(abs(a-b)>2 for key in ("emitted", "received") for a,b in zip(run[key],refined[key])):
                raise ValueError("Speed stamps changed by more than two bins on refinement")
            lo, hi = refined["crossing_speed_bounds"]
            if epsilon == 0 and not lo <= forecast[0] <= forecast[1] <= hi:
                raise ValueError("Universal probe missed the independent clock forecast")
            if epsilon and not hi < forecast[0]:
                raise ValueError("Changed passive coupling was not distinguished")
            balance = [float(zlow)/sqrt(1-lo*lo), float(zhigh)/sqrt(1-hi*hi)]
            if (balance[0] <= 1 <= balance[1]) != (epsilon == 0):
                raise ValueError("Clock-weighted kinetic energy did not resolve the altered coupling")
            crossing = check_fixture_integral(mu, epsilon, refined["crossing_speed_bounds"])
            rows_for_arm.append(dict(inertial_mass=mass, extra_potential=epsilon,
                                     audited_exact_fixture_speed=crossing,
                                     final_over_initial_clock_weighted_energy=balance, **refined))
        rows.append(dict(arm=label, emitted_gap=record["emitted"],
                         received_gap=record["received"][1]-record["received"][0],
                         predicted_speed_bounds=forecast, drops=rows_for_arm))
    return rows


def native_panel(data):
    # The phase-winding sensor assigns every outcome its unconditional Born weight.
    # The zero-on-absence observable measures guide current, in ports/exposure.
    # sin(k) is the current eigenvalue for the registered nearest-neighbour
    # dispersion 17-cos(k); positive winding travels toward rising ring index.
    changes = []
    for trial in data["trials"]:
        if trial["calibrated_free_energies"] != [16,16.5,17.5,18,17.5,16.5]:
            raise ValueError("Probe-inertia calibrations differ")
        arms = []
        for source in trial["source"]:
            row = source["finite_open"][-1]
            p = [Q(str(x)) for x in row["winding_probabilities"]]
            current = (p[1]+p[2]-p[4]-p[5])
            if row["exposure"] != 1/16:
                raise ValueError("Different release window")
            arms.append((current, 1-sum(p)))
        diff = arms[1][0] - arms[0][0]
        speed_change = float(diff)*sqrt(3)/2
        # Even extending the reader to the missed outcomes with any value in
        # [-1,1] cannot reverse these signs. Six probabilities rounded to 1e-10.
        unresolved = float(arms[0][1] + arms[1][1]) + 2e-9
        changes.append(dict(tag=trial["tag"], medium=trial["medium"],
                            current_change=speed_change,
                            all_bounded_assignments=[speed_change-unresolved,speed_change+unresolved],
                            current_change_units_sqrt3_over_2=str(diff),
                            outside_probabilities=list(map(float, (arms[0][1],arms[1][1])))))
    odd0, odd1 = (Q(v["current_change_units_sqrt3_over_2"]) for v in changes)
    if odd0 + odd1 != 0 or odd1 < Q(1,2):
        raise ValueError("Ring winding reversal failed")
    rates = [Q(r["emitted_spacing"], r["received_spacing"]) for r in data["optical"]["modes"]]
    if len(rates) != 8 or set(rates) != {1}:
        raise ValueError("Different matched optical records")
    return dict(named_clock_stations=data["optical"]["stations"], ring=data["exterior_ring"],
                mode_rates=list(map(str,rates)), probes=changes,
                common_guide_current_change=0, local_coincident_moving_reflector_read=False)


def experiment(archive):
    files = [ROW/"source_force/readings.json", ROW/"radial_clock_ruler/receipt.json"]
    source, dust = [json.loads(f.read_bytes()) for f in files]
    manifests = source["manifests"]
    if archive is not None:
        for name, expected in manifests.items():
            if digest(archive/name/"manifest.json") != expected:
                raise ValueError("Different archive manifest for " + name)
    return dict(release="20261203-electric-seams-v1", manifest_sha256=manifests,
                source_files={str(p.relative_to(ROW)):digest(p) for p in files},
                native=native_panel(source), flat_recoil={str(m):flat_recoil(m) for m in (1,3)},
                dust_tick=TICK, dust_reflection_window=H, dust=dust_panel(dust))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, help="verify the mounted run manifests")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    readings = experiment(args.archive)
    receipt = HERE/"receipt.json"
    if args.write:
        receipt.write_text(json.dumps(readings, indent=2) + "\n")
    elif json.loads(receipt.read_bytes()) != readings:
        raise SystemExit("Clock or flight readings differ from the deposited replay")
    print("Reproduced two guide-current changes, two flat recoil measurements, four universal drops and two changed-coupling controls.")
