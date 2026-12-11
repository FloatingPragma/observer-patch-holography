"""Receiving patch's free-flight display, using only booking labels and terminal counters.

Usage: python display.py flight.json  (or use - for a JSON tape on stdin).
The commissioned timer has an exponential uncapped law and a common duration
on the enrolled neutral and charged contacts. Actual cap flags bound censoring.
"""

import argparse
import json
from math import ceil, cos, floor, fsum, log, pi, sqrt
from pathlib import Path
import sys


PATH = (1557806168, 1557806192, 1557806148, 1557806856, 1557806904, 1557806884)
LAUNCH = 2
ARMS = {(a,b) for u,v in zip(PATH, PATH[1:]) for a,b in ((u,v),(v,u))}
PRECISION = 10**8
NUMERIC_ALLOWANCE = 1e-10


def band(low, high):
    return [floor(low*PRECISION)/PRECISION, None if high is None else ceil(high*PRECISION)/PRECISION]


def count_vector(values, length):
    if not isinstance(values,list) or len(values) != length:
        raise ValueError("Wrong number of address outcomes")
    if any(type(n) is not int or n < 0 for n in values):
        raise ValueError("A detector counter is not a nonnegative integer")
    return values


def censored_probability(counts, n, events, selected_bin, radius):
    """Bound the uncapped event probability, including every censored copy.

    A before-cap success certifies an uncapped success, and a before-cap
    failure certifies an uncapped failure. Either result is possible for a
    capped copy, regardless of the address its owner actually read at the cap.
    """
    if set(counts) != {"before_cap","at_cap"}:
        raise ValueError("Both timer outcomes must be retained")
    total = 0
    known_success = known_failure = 0
    for phase in ("before_cap","at_cap"):
        if events == 2:
            rows = [count_vector(counts[phase],events)]
        else:
            births = counts[phase]
            if not isinstance(births,list) or len(births) != 4:
                raise ValueError("All four birth branches must be recorded")
            rows = [count_vector(row,events) for row in births]
        phase_total = sum(sum(row) for row in rows)
        total += phase_total
        if phase == "before_cap":
            known_success = sum(row[selected_bin] for row in rows)
            known_failure = phase_total-known_success
    if total != n:
        raise ValueError("Address and censoring counters disagree with the commissioned trial count")
    return max(0., known_success/n-radius), min(1., 1-known_failure/n+radius)


def duration_from_probability(p):
    # An exponentially timed neutral dimer transfers with x²/(2+2x²).
    return sqrt(2*p/(1-2*p))


def reference_clock(timer, n, radius):
    directions = timer["arm_directions"]
    banks = timer["counts_by_arm_direction"]
    if (len(banks) != len(ARMS) or len(directions) != len(ARMS)
            or set(map(tuple,directions)) != ARMS):
        raise ValueError("The ten booked neutral arm directions do not match")
    low, high = 0., None
    for counts in banks:
        p_lo,p_hi = censored_probability(counts,n,2,1,radius)
        if p_lo >= .5:
            return None, "incompatible neutral transfers"
        low = max(low,duration_from_probability(p_lo))
        if p_hi < .5:
            upper = duration_from_probability(p_hi)
            high = upper if high is None else min(high,upper)
    if high is not None and low > high:
        return None, "incompatible reciprocal clocks"
    if low <= 0 or high is None:
        return None, "unresolved reference clock"
    return (low,high), "resolved"


def spectral_weights():
    # The registered open-path odd-exchange projector sum has energies
    # 1-cos(k). Square its normalized cosine modes at the source address.
    frequencies = [cos(pi*j/len(PATH)) for j in range(len(PATH))]
    weights = [2*cos(pi*j*(LAUNCH+.5)/len(PATH))**2/len(PATH) for j in range(len(PATH))]
    weights[0] /= 2
    saturation = fsum(w*w for w in weights)
    pairs = [(2*weights[i]*weights[j], frequencies[i]-frequencies[j])
             for i in range(len(PATH)) for j in range(i)]
    return saturation, pairs


def scale_at(p, saturation, pairs):
    """Invert the strictly decreasing Laplace-averaged return over all rates."""
    if p >= 1:
        return 0.
    if p <= saturation:
        return None
    target = p-saturation
    def excess(s):
        return fsum(w/(1+(s*gap)**2) for w,gap in pairs)
    low, high = 0., 1.
    while excess(high) > target:
        high *= 2
    for _ in range(80):
        mid = (low+high)/2
        if excess(mid) > target:
            low = mid
        else:
            high = mid
    return (low+high)/2


def plate_readout(plate, n, radius, clock):
    booking = plate["random_timer_booking"]
    if booking["area"] != "balanced" or tuple(booking["path"]) != PATH or booking["source"] != PATH[LAUNCH]:
        raise ValueError("The timed bank is outside the balanced six-address launch booking")
    low, high = censored_probability(plate["random_timer_counts"],n,len(PATH),LAUNCH,radius)
    saturation,pairs = spectral_weights()
    if high <= saturation:
        return dict(status="incompatible free return", uncapped_return=band(low,high))
    if clock is None:
        return dict(status="reference unavailable", uncapped_return=band(low,high))
    s_low = scale_at(high,saturation,pairs)
    s_high = scale_at(low,saturation,pairs)
    duration_low,duration_high = clock
    j_low = max(0.,s_low-NUMERIC_ALLOWANCE)/duration_high
    j_high = None if s_high is None else (s_high+NUMERIC_ALLOWANCE)/duration_low
    if j_high is None and j_low == 0:
        status = "unresolved across all rates"
    elif j_high is None:
        status = "upper rate unresolved"
    elif j_low == 0:
        status = "compatible with zero rate"
    else:
        status = "positive finite inertia"
    return dict(status=status, uncapped_return=band(low,high), hopping_rate=band(j_low,j_high),
                flight_inertia=band(0. if j_high is None else 1/j_high,None if j_low == 0 else 1/j_low))


def decode(tape):
    """Raw branch/address counts and calibration flags suffice for both scales."""
    n = tape["shots_per_panel"]
    if type(n) is not int or n <= 0 or not tape["plates"]:
        raise ValueError("Positive commissioned trials and at least one plate are required")
    # Two one-sided Hoeffding events bound each uncapped probability. The
    # union covers every displayed address/timer ratio, including controls.
    tails = 2*(len(ARMS)+len(tape["plates"]))
    radius = sqrt(log(tails/.01)/(2*n)) + NUMERIC_ALLOWANCE
    clock,status = reference_clock(tape["timer"],n,radius)
    output = dict(status=status, simultaneous_coverage_lower=.99,
                  neutral_duration=band(*clock) if clock else None, plates={})
    for name,plate in tape["plates"].items():
        output["plates"][name] = plate_readout(plate,n,radius,clock)
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tape", help="JSON file or - for standard input")
    args = parser.parse_args()
    try:
        tape = json.load(sys.stdin) if args.tape == "-" else json.loads(Path(args.tape).read_text(encoding="utf-8"))
        print(json.dumps(decode(tape),indent=2,allow_nan=False))
    except (KeyError,TypeError,ValueError) as err:
        parser.exit(2, f"Invalid free-flight tape: {err}\n")


if __name__ == "__main__":
    main()
