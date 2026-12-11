"""Read three free optical frequencies at two stations in local material actions."""

import argparse
import json
import math
from hashlib import sha256
from itertools import product
from pathlib import Path

import numpy as np

from ....observer_tests.photon.charge_loop_quantum import measure as sender
from .transfer import OpticalRoom


HERE = Path(__file__).resolve().parent
SITES = {"sender": (sender.SOURCE, 1557806887), "receiver": (sender.METER, 1557806151)}
WAITS = 145
HELD = (163, 197, 241)
LAGS = range(4, 22)
SHOTS = 2**40
SCALE = 10**9
GRID = 2**30
MINOR_LAG = 11
MINOR_WAITS = (22, 61, 93)
# Four station/field series with complementary blank quadratures. Only the
# remote station opens the three held waits. Each material hand has one bank.
BANKS = 4 * (WAITS + 2) + 2 * len(HELD) + 3
EPS = math.sqrt(math.log(2 * BANKS / 0.01) / (2 * SHOTS)) + 0.5 / GRID + 1e-13


def count(label, probability):
    seed = int.from_bytes(sha256(label.encode("ascii")).digest()[:16], "big")
    ticket = round(float(probability) * GRID)
    if not 0 <= ticket <= GRID:
        raise ValueError("Invalid binary meter probability")
    return int(np.random.default_rng(seed).binomial(SHOTS, ticket / GRID))


def outward(interval):
    return [math.floor(interval[0] * SCALE), math.ceil(interval[1] * SCALE)]


def acquisition(room, pilot, route, tag, held):
    # A complete, deterministic launch versus its centered parked reference.
    # The receiver takes the imaginary Ramsey quadrature relative to that reference.
    alpha = room.history(pilot)
    beta = room.history(route)
    cap = 2 * np.linalg.norm(alpha) * np.linalg.norm(beta)
    if cap >= np.pi / 2:
        raise ValueError("The launch and receiver gains do not certify the sine branch")
    visibility = math.exp(-np.vdot(beta, beta).real / 2)
    blank = count(tag + "/parked-X", (1 + visibility) / 2)
    blank_y = count(tag + "/parked-Y", 0.5)
    samples = []
    for wait in (*range(WAITS), *held):
        marked = alpha * room.phase**(wait + len(route))
        angle = 2 * np.vdot(marked, beta).imag
        samples.append(count(f"{tag}/Y/{wait}", (1 + visibility * math.sin(angle)) / 2))
    record = {"parked_X_yes": blank, "parked_Y_yes": blank_y,
              "marked_Y_yes": samples[:WAITS], "held_Y_yes": samples[WAITS:],
              "phase_absolute_ceiling_nanorad": math.ceil(cap * SCALE)}
    amplitudes = 2 * np.abs(alpha) * np.abs(beta)
    return record, amplitudes


def phase_intervals(record, key="marked_Y_yes"):
    ceiling = record["phase_absolute_ceiling_nanorad"] / SCALE
    if not 0 <= ceiling < math.pi / 2:
        raise ValueError("The gain calibration does not select a single sine branch")
    readings = [record["parked_X_yes"], record["parked_Y_yes"], *record[key]]
    if any(type(n) is not int or not 0 <= n <= SHOTS for n in readings):
        raise ValueError("A binary count is outside its incident bank")
    vis = 2 * record["parked_X_yes"] / SHOTS - 1
    sine = 2 * np.array(record[key]) / SHOTS - 1
    if vis <= 2 * EPS:
        raise ValueError("The receiver has unresolved reference visibility")
    # Y_mark = X_blank sin(delta) + Y_blank cos(delta); the measured blank
    # allows either sign of its residual quadrature.
    error = abs(2 * record["parked_Y_yes"] / SHOTS - 1) + 4 * EPS
    bounds = np.array([(sine + s * error) / (vis + t * 2 * EPS)
                       for s in (-1, 1) for t in (-1, 1)])
    if np.max(abs(bounds)) >= 1:
        raise ValueError("The sine reading does not resolve a single phase interval")
    intervals = np.arcsin(np.stack([bounds.min(axis=0), bounds.max(axis=0)], axis=1))
    intervals[:, 0] = np.maximum(intervals[:, 0], -ceiling)
    intervals[:, 1] = np.minimum(intervals[:, 1], ceiling)
    if np.any(intervals[:, 0] > intervals[:, 1]):
        raise ValueError("The observed phase exceeds the calibrated gain ceiling")
    return intervals


def signed_minor(record):
    """Enclose one rank-three witness in trillionths of a radian cubed."""
    intervals = [outward(bounds) for bounds in phase_intervals(record)]
    rows = []
    for t in MINOR_WAITS:
        row = []
        for offset in (2 * MINOR_LAG, MINOR_LAG):
            left, right = intervals[t - offset], intervals[t + offset]
            row.append([a + b for a, b in zip(left, right, strict=True)])
        rows.append([*row, intervals[t]])
    # Each time series from one undamped frequency contributes one outer
    # product. Two such frequencies force this determinant to vanish for any
    # phases and amplitudes. Bound all six terms by exact integer arithmetic.
    low = high = 0
    for i, j, k, sign in ((0, 1, 2, 1), (1, 2, 0, 1), (2, 0, 1, 1),
                          (2, 1, 0, -1), (1, 0, 2, -1), (0, 2, 1, -1)):
        terms = [sign * a * b * c for a, b, c in product(rows[0][i], rows[1][j], rows[2][k])]
        low += min(terms)
        high += max(terms)
    unit = SCALE**3 // 10**12
    return [low // unit, -(-high // unit)]


def cosine_bands(intervals, lag):
    """Bound the three reciprocal pole pairs from counts at a single lag."""
    y = intervals.mean(axis=1)
    e = np.diff(intervals, axis=1).ravel() / 2
    t = np.arange(3 * lag, len(y) - 3 * lag)

    def symmetric(values, j):
        return values[t + j * lag] + values[t - j * lag]

    design = np.stack([symmetric(y, 2), symmetric(y, 1), y[t]], axis=1)
    err = np.stack([symmetric(e, 2), symmetric(e, 1), e[t]], axis=1)
    inv = np.linalg.pinv(design)
    direct = -symmetric(y, 3)
    centre = inv @ direct
    # Coefficients of six unit-circle roots are bounded by C(6,j).
    prior = np.array([6, 15, 20])
    numerical = abs(np.eye(3) - inv @ design) @ prior + 1e-10
    envelope = prior
    for _ in range(6):
        radius = abs(inv) @ (symmetric(e, 3) + err @ envelope) + numerical
        envelope = np.minimum(prior, abs(centre) + radius)
    discrepancy = abs(design @ centre - direct)
    limit = abs(design) @ radius + err @ envelope + symmetric(e, 3) + 1e-10
    if np.any(discrepancy > limit):
        raise ValueError(f"Three-mode recurrence contradicted on lag {lag}")
    # Set x=2 cos(lag*w). Opposite *guaranteed* signs certify a root in
    # each interval. The fixed three-mode class gives at most three roots.
    x = np.linspace(-2, 2, 65537)
    basis = np.stack([x*x - 2, x, np.ones_like(x)])
    nominal = x**3 - 3*x + centre @ basis
    error = radius @ abs(basis) + 1e-12
    signs = np.where(nominal > error, 1, np.where(nominal < -error, -1, 0))
    known = np.flatnonzero(signs)
    changes = np.flatnonzero(np.diff(signs[known]))
    if len(changes) != 3:
        return []
    return [(x[known[j]], x[known[j + 1]]) for j in changes]


def unalias(bands, lag):
    angles = []
    for lo, hi in bands:
        a, b = math.acos(hi / 2), math.acos(lo / 2)
        for half in range(lag):
            low, high = (a, b) if half % 2 == 0 else (math.pi - b, math.pi - a)
            angles.append(((half * math.pi + low) / lag - 1e-12,
                           (half * math.pi + high) / lag + 1e-12))
    return angles


def fit(record):
    intervals = phase_intervals(record)
    bands = [(0.0, math.pi)]
    certified = []
    for lag in LAGS:
        roots = cosine_bands(intervals, lag)
        if not roots:
            continue
        certified.append((lag, roots))
        aliases = unalias(roots, lag)
        bands = [(max(a, c), min(b, d)) for a, b in bands for c, d in aliases
                 if max(a, c) <= min(b, d)]
    if len(bands) != 3:
        raise ValueError(f"Found {len(bands)} possible frequency bands after removing aliases")
    # At least one lag must associate the surviving bands one-to-one with
    # its three proved roots. This rules out counting two aliases of one line.
    for lag, roots in certified:
        labels = [[j for j, root in enumerate(roots)
                   if any(c <= a and b <= d for c, d in unalias([root], lag))] for a, b in bands]
        if sorted(labels) == [[0], [1], [2]]:
            return sorted(bands)
    raise ValueError("The surviving intervals do not identify three separate lines")


def read_hand(tag, action):
    # Equal-charge colours, one material exchange gap. The initially held
    # colour moves with probability sin²(action/2) on the first branch.
    yes = count("spectroscopy/hand/" + tag, math.sin(action / 2)**2)
    interval = [2 * math.asin(math.sqrt(yes / SHOTS + sign * EPS)) for sign in (-1, 1)]
    return {"neighbour_colour_yes": yes, "action_nanorad": outward(interval)}


def divide(a, b):
    return [a[0] / b[1], a[1] / b[0]]


def forecast_receiver(sender_bands, receiver):
    """Use sender frequencies and past receiver counts to forecast distant waits."""
    w = np.mean(sender_bands, axis=1)
    dw = np.max(np.diff(sender_bands, axis=1)) / 2
    cap = receiver["phase_absolute_ceiling_nanorad"] / SCALE
    mid = WAITS // 2

    def design(t):
        phases = np.outer(np.asarray(t) - mid, w)
        return np.hstack([np.cos(phases), np.sin(phases)])

    training = phase_intervals(receiver)
    weights = design(HELD) @ np.linalg.pinv(design(range(WAITS)))
    forecast = weights @ training.mean(axis=1)
    # Sum of the three modal amplitudes <= 2 ||launch|| ||receiver||.
    # Moving each line by at most dw changes a trace by <= cap * elapsed * dw.
    training_error = np.diff(training, axis=1).ravel() / 2 + cap * abs(np.arange(WAITS) - mid) * dw
    residual = np.max(abs(design(HELD) - weights @ design(range(WAITS))), axis=1)
    radius = abs(weights) @ training_error + cap * (abs(np.array(HELD) - mid) * dw + 2*residual) + 1e-10
    prediction = [outward((y-e, y+e)) for y, e in zip(forecast, radius, strict=True)]
    observed = [outward(v) for v in phase_intervals(receiver, "held_Y_yes")]
    assert all(lo <= a <= b <= hi for (lo, hi), (a, b) in zip(prediction, observed, strict=True))
    return {"forecast_nanorad": prediction, "held_nanorad": observed}


def measure():
    room, wiring, (forward, _, remote), _ = sender.setup()
    native_source = json.loads((HERE / "native.json").read_bytes())
    wiring_digest = sha256(sender.WIRING.read_bytes()).hexdigest()
    if (native_source["manifest_sha256"] != wiring["manifestSHA256"]
            or native_source["wiring_sha256"] != wiring_digest
            or native_source["clock_contacts"] != [list(pair) for pair in SITES.values()]
            or native_source["clock_dimer_words"] != [1, 2]):
        raise ValueError("Material clock contacts or source chart differ from the native replay")
    pilot = sender.spaced(forward, 7)
    hands = {tag: read_hand(tag, action) for tag, action in
             (("sender", 0.3), ("receiver", 0.3), ("receiver_slow", 0.225))}
    panels = {}
    frequencies = {}
    forecasts = {}
    for name, h in (("native", sender.H), ("short_field_dwell", 1/4)):
        optical = OpticalRoom(room.C, h)
        local_bands = {}
        for site, tours in (("sender", forward), ("receiver", remote)):
            tag = f"{name}/{site}"
            route = sender.spaced(tours, 7)
            record, amplitudes = acquisition(optical, pilot, route, tag, HELD if site == "receiver" else ())
            bands = fit(record)
            local_bands[site] = bands
            per_booking = [outward(band) for band in bands]
            clock = hands[site]["action_nanorad"]
            material = [outward(divide(band, clock)) for band in per_booking]
            frequencies[tag] = material
            minor = signed_minor(record)
            assert minor[1] < 0 or minor[0] > 0
            panels[tag] = {**record, "per_booking_nanorad": per_booking,
                           "signed_minor_trillionths_rad_cubed": minor,
                           "per_material_action_billionths": material}
            actual = 2 * np.arcsin(h * np.sqrt(room.k) / 2)
            # Each mode contributes a sinusoid with this maximum absolute phase.
            # Record the prediction after count-only fitting so neither the
            # frequencies nor the individual amplitudes can enter the decoder.
            panels[tag]["computed_angles_nanorad_per_booking"] = [round(SCALE * x) for x in actual]
            panels[tag]["computed_modal_amplitudes_nanorad"] = [round(SCALE * a) for a in amplitudes]
            assert all(lo <= w <= hi for (lo, hi), w in zip(bands, actual, strict=True))
        forecasts[name] = forecast_receiver(local_bands["sender"], panels[f"{name}/receiver"])
    # These ratios use only receiver readouts. Clock calibration is identical
    # in both field arms, so it cancels from their frequency ratios.
    changed = panels["short_field_dwell/receiver"]["per_booking_nanorad"]
    native = panels["native/receiver"]["per_booking_nanorad"]
    scales = [outward(divide(a, b)) for a, b in zip(changed, native, strict=True)]
    assert max(lo for lo, _ in scales) > min(hi for _, hi in scales)
    slow = [outward(divide(band, hands["receiver_slow"]["action_nanorad"])) for band in native]
    clock_scale = outward(divide(hands["receiver"]["action_nanorad"], hands["receiver_slow"]["action_nanorad"]))
    same = [outward(divide(a, b)) for a, b in zip(frequencies["native/receiver"],
                                                   frequencies["native/sender"], strict=True)]
    assert all(lo <= SCALE <= hi for lo, hi in same)
    return {"release": native_source["release"], "manifest_sha256": wiring["manifestSHA256"],
            "wiring_sha256": wiring_digest, "source": sender.SOURCE,
            "station_and_hand_contact": SITES, "copies_per_bank": SHOTS,
            "simultaneous_coverage_percent": 99, "waits_from_end_of_marker": list(range(WAITS)),
            "rank_witness_lag": MINOR_LAG, "rank_witness_central_waits": MINOR_WAITS,
            "held_receiver_waits": HELD, "held_receiver_from_sender_lines": forecasts,
            "hands": hands, "panels": panels, "receiver_over_sender_native_billionths": same,
            "changed_field_over_native_per_line_billionths": scales,
            "common_scale_from_slow_receiver_hand_billionths": clock_scale,
            "native_lines_per_slow_receiver_action_billionths": slow}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write", action="store_true")
    mode.add_argument("--verify", action="store_true")
    flags = parser.parse_args()
    encoded = json.dumps(measure(), indent=2) + "\n"
    path = HERE / "spectroscopy.json"
    if flags.write:
        path.write_text(encoded, encoding="utf-8", newline="\n")
    elif json.loads(encoded) != json.loads(path.read_bytes()):
        raise SystemExit("Local material clock and optical line readings differ")
