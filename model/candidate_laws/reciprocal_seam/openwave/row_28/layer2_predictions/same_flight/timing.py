"""Time two field marks with local material hands calibrated on separate bookings."""

from functools import cache
from hashlib import sha256
from itertools import combinations
from math import asin, ceil, floor, hypot, log, pi, sqrt
from numbers import Real
from pathlib import Path

import numpy as np

from model.executable_model.carrier import CELL_SEAMS
from model.experiments.joined_seam.replay import KAPPA
from tools.strict_json import load
from .....clocks.audit import UNIT
from .....electric import CHARGE_THIRDS, repair_terms
from ....row_29.layer2_receiver.native_line import MANIFEST


SOURCE = 1557806148
RECEIVER = 1557806169
SECOND_RECEIVER = 1557806856
WIRING = Path(__file__).resolve().parents[3] / "row_30/collective-wiring.json"
SHOTS = 2**25
GRID = 2**36
# One joint 99% confidence budget for all calibration and flight quadratures.
BANK_LIMIT = 65536
PROB_ERROR = sqrt(log(2*BANK_LIMIT/.01)/(2*SHOTS)) + .5/GRID
CAL_STEPS = 24
LAUNCHES = {5: 1, 29: -1}
STOP = 33


@cache
def chip(owner):
    """Reserve non-gateway ports in each observer's own icosahedral cell."""
    from .line import TIMING_MOUTHS
    if owner not in (SOURCE, RECEIVER, SECOND_RECEIVER):
        raise ValueError("Unregistered timing station")
    wiring = load(WIRING)
    if wiring["manifestSHA256"] != MANIFEST:
        raise ValueError("Clock wiring belongs to a different aperture")
    mouths = TIMING_MOUTHS[owner]
    if len(set(mouths)) != 3 or any(mouths[edge["slot_"+end]] != edge["port_"+end]
                                     for edge in wiring["edges"] for end in ("a", "b")
                                     if edge[end] == owner):
        raise ValueError("Clock station disagrees with its enrolled physical gateways")
    count = 3 if owner == SOURCE else 2
    ports = next(group for group in combinations(sorted(set(range(12))-set(mouths)), count)
                 if all(pair in CELL_SEAMS for pair in combinations(group, 2)))
    # A single neutral upper and vacancies close the ordinary guard. Each
    # occupied-vacant bond contributes contrast plus (I-SWAP)/2 on its two sites.
    for pair in ((4, 0), (0, 4), (0, 0)):
        term, = repair_terms(*pair)
        if (term.left, term.right, term.flux, term.collar) != (*pair, 0, None) or CHARGE_THIRDS[4]:
            raise ValueError("Clock preparation changes the primary electric service")
    h = np.zeros((count, count))
    for a, b in combinations(range(count), 2):
        h[a, a] += KAPPA + .5
        h[b, b] += KAPPA + .5
        h[a, b] = h[b, a] = -.5
    energy, modes = np.linalg.eigh(h)
    ground = np.ones(count)/sqrt(count)
    bright = np.eye(count)[0] - ground*ground[0]
    bright /= np.linalg.norm(bright)
    prep = np.column_stack((ground+bright, ground+1j*bright))/sqrt(2)
    swing = ground[0]*bright[0]
    return ports, energy, modes, modes.T @ prep, swing


def acquire_hand(owner, duties, bank):
    _, energy, modes, opening, _ = chip(owner)
    if any(not 0 <= duty <= 2 for duty in duties):
        raise ValueError("Clock exposure outside the declared phase-unwrapping range")
    duration = UNIT*np.r_[0., np.cumsum(duties)]
    # The two local port populations are measured on identically scheduled copies.
    amplitudes = (np.exp(-1j*np.outer(duration, energy))*modes[0]) @ opening
    p = np.rint(abs(amplitudes)**2 * GRID)/GRID
    seed = int.from_bytes(sha256(f"late-material/{owner}/{bank}".encode()).digest()[:16], "big")
    counts = np.random.default_rng(seed).binomial(SHOTS, p).tolist()
    return counts


def phase_span(owner, counts):
    """Read elapsed angle from quadratures, retaining the calibrated winding."""
    _, energy, _, _, swing = chip(owner)
    if len(counts) < 2:
        raise ValueError("The material interval needs two local events")
    axes = (np.asarray(counts)/SHOTS-.5)/swing
    if axes.shape != (len(counts), 2) or not np.all(np.isfinite(axes)):
        raise ValueError("Missing or non-finite local quadrature")
    err = PROB_ERROR/swing
    for x, y in axes:
        lo = hypot(max(0., abs(x)-err), max(0., abs(y)-err))
        hi = hypot(abs(x)+err, abs(y)+err)
        if not lo <= 1 <= hi:
            raise ValueError("Local quadratures rule out the calibrated clock visibility")
    error = asin(sqrt(2)*err)
    expected_max = (max(energy)-min(energy))*2*UNIT
    if expected_max+2*error >= pi:
        raise ValueError("The allowed clock pulses do not resolve a winding")
    phase = np.unwrap(np.arctan2(axes[:, 1], axes[:, 0]))
    if min(np.diff(phase)) < -2*error or max(np.diff(phase)) > expected_max+2*error:
        raise ValueError("A local phase jump exceeds the booked exposure envelope")
    span = phase[-1]-phase[0]
    return max(0., float(span-2*error)), float(span+2*error)


def outward(interval):
    a, b = interval
    return [floor(1e8*a)/1e8, ceil(1e8*b)/1e8]


def ratio(numerator, denominator):
    if not 0 < denominator[0] <= denominator[1] or not 0 <= numerator[0] <= numerator[1]:
        raise ValueError("The duration ratio has an unresolved denominator")
    return outward((numerator[0]/denominator[1], numerator[1]/denominator[0]))


@cache
def calibration(owner):
    counts = acquire_hand(owner, [1]*CAL_STEPS, "direct-bookings")
    angles = phase_span(owner, counts)
    return {"standard_pulses": CAL_STEPS, "XY_counts": counts,
            "radians_per_pulse": outward((angles[0]/CAL_STEPS, angles[1]/CAL_STEPS))}


def clock_panel(owner, first, last, duty=1, bank="measurement"):
    """Elapsed local time in calibrated pi/6 exchange pulses between two readings.

    A duty sequence is indexed by the ending field sample minus one. The local
    chip is reset at the first event and read on each intervening appointment.
    """
    if not 0 <= first < last:
        raise ValueError("The second local event must follow the first")
    if isinstance(duty, Real):
        duties = [float(duty)]*(last-first)
    else:
        if len(duty) < last:
            raise ValueError("The clock schedule stops before the last local event")
        duties = [float(value) for value in duty[first:last]]
    counts = acquire_hand(owner, duties, f"{bank}/{first}/{last}/{duties}")
    angles = phase_span(owner, counts)
    return {"owner": owner, "clock_ports": list(chip(owner)[0]), "field_sample_ids": [first, last],
            "XY_counts": counts, "elapsed_pulses": ratio(angles, calibration(owner)["radians_per_pulse"])}


def decode_counts(counts, unit_counts):
    """Causal local decoder for signed pulses, using finite detector readings only."""
    first = next((i for i, x in enumerate(unit_counts) if abs(x) > 2), None)
    if first is None:
        raise ValueError("The training pulse did not reach this instrument")
    response = unit_counts[first:]
    events = []
    for i, current in enumerate(counts):
        prediction = sum(sign*response[i-event] for event, sign in events if i-event < len(response))
        # Rounding four endpoint readings costs at most two counts per contrast.
        # Include that bound for each earlier template and the trial pulse.
        allowed = [m for m in (-1, 0, 1) if abs(current-prediction-m*response[0])
                   <= 2*(1+len(events)+abs(m))]
        if len(allowed) != 1:
            raise ValueError("The local record does not resolve a unique pulse label")
        if allowed[0]:
            events.append((i, allowed[0]))
    return [(i+1, label) for i, label in events]


def decode_arrivals(remote, impulse):
    """Causally strip earlier impulse tails from the receiver's own readings.

    Only the local arrival tick and signed label are returned. The decoder is
    given no emission times or source weights from the trial under test.
    """
    first = next((n for n, value in enumerate(impulse) if value), None)
    if first is None:
        raise ValueError("Receiver calibration has no detected onset")
    kernel = impulse[first:]
    events = []
    for i, value in enumerate(remote):
        residual = value - sum(label*kernel[i-(tick-1)] for tick, label in events
                               if i-(tick-1) < len(kernel))
        if residual:
            label = residual/kernel[0]
            if label not in (-1, 1):
                raise ValueError("Unidentified field marker at receiver")
            events.append((i+1, int(label)))
    return events


def marker_panel(reverse=False, shared_receiver=False):
    from .line import packet
    training = packet({1: 1}, STOP, reverse, shared_receiver)
    impulse = training["receiver_increment"]
    trials = {}
    for name, weights in (("paired", LAUNCHES), ("parked", {}), ("missing_second", {5: 1}),
                          ("reversed_signs", {5: -1, 29: 1})):
        data = packet(weights, STOP, reverse, shared_receiver)
        near = [(tick, int(label)) for tick, label in enumerate(data["source_write"], 1) if label]
        far = decode_arrivals(data["receiver_increment"], impulse)
        if [x[1] for x in near] != [x[1] for x in far]:
            raise ValueError("Source and receiver disagree on the ordered marker words")
        trials[name] = {"source": near, "receiver": far,
                        "complete_pair": [x[1] for x in far] == [1, -1]}
    return trials


def result():
    marks = marker_panel()
    paired = marks["paired"]
    intervals = {}
    for station, keys in ((SOURCE, "source"), (RECEIVER, "receiver")):
        first, last = (tick for tick, _ in paired[keys])
        intervals[keys] = clock_panel(station, first, last, bank="markers")
    return {"copies_per_quadrature": SHOTS, "maximum_simultaneous_banks": BANK_LIMIT,
            "absolute_probability_error": outward((0, PROB_ERROR))[1],
            "calibrations": {str(owner): calibration(owner) for owner in (SOURCE, RECEIVER)},
            "field_markers": marks, "material_intervals": intervals,
            "duration_ratio": ratio(intervals["receiver"]["elapsed_pulses"],
                                    intervals["source"]["elapsed_pulses"])}
