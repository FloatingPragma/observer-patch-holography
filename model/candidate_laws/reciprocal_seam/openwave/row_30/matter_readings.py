"""Read a neutral stock's translation phases and its free two-sublattice beat on fresh copies."""

import argparse
from hashlib import sha256
import json
from math import acos, asin, ceil, cos, floor, pi, sin, sqrt, tau
from pathlib import Path

import numpy as np
from scipy.linalg import expm
from scipy.sparse import eye
from scipy.sparse.linalg import expm_multiply
from scipy.stats import beta

from model.experiments.joined_seam.replay import KAPPA, LOADS, VACANT, WEAK_UP
from ...electric import repair_terms, swap_term
from ..receipts import matches
from ..row_02.energy_exchange.observer_route_clocks import elapsed
from ..row_29.wave_clock import commission_hand, tangent
from .matter_band import material_generator


OUT = Path(__file__).with_name("matter-readings.json")
SIZE = 48
SHOTS = 1 << 18
GRID = 1 << 32
MAX_BANKS = 128
# These service bookings are dated by a separate local clock. The observer
# analysis receives the port hand's two elapsed readings.
BOOKINGS = (1, 8)
EXPOSURES = (0.5, 4.)
ALIAS_BOOKING = 6
ALIAS_EXPOSURE = 3.
SECTORS = (14, 16, 18)
OFFSETS = (0, 1, 3, 12)


def counter(label, probability):
    """Issue a separately keyed bank of uniform 32-bit draws; retain every trial."""
    if not -1e-12 <= probability <= 1 + 1e-12:
        raise ValueError("Invalid pointer probability")
    threshold = round(float(np.clip(probability, 0, 1)) * GRID)
    seed = int.from_bytes(sha256(("OW30-neutral-1/" + label).encode()).digest()[:16], "big")
    rng = np.random.Generator(np.random.PCG64(seed))
    draws = rng.integers(0, GRID, size=SHOTS, dtype=np.uint32)
    return int(np.count_nonzero(draws < threshold)) if threshold < GRID else SHOTS


def probability_interval(clicks):
    """Simultaneous 99% Clopper-Pearson bounds over at most MAX_BANKS, including digitization."""
    if not 0 <= clicks <= SHOTS:
        raise ValueError("Invalid bank of material readings")
    tail = .01 / (2 * MAX_BANKS)
    low = beta.ppf(tail, clicks, SHOTS - clicks + 1) if clicks else 0.
    high = beta.ppf(1-tail, clicks+1, SHOTS-clicks) if clicks < SHOTS else 1.
    return max(0., low - .5/GRID), min(1., high + .5/GRID)


def micro_interval(interval):
    """Round reported angular frequency intervals outwards to integer microunits."""
    return [floor(1e6*interval[0]), ceil(1e6*interval[1])]


def translation_routes(size):
    """Two complete matchings give a positive cell shift on A and the inverse shift on B."""
    owner, _, edges = tangent(size)
    seams = set(edges)
    routes = []
    for dm, dn in ((1, 0), (0, 1)):
        same = np.full(2*size**2, -1, dtype=int)
        cross = same.copy()
        for m in range(size):
            for n in range(size):
                a, b = owner(m, n, 0), owner(m, n, 1)
                target = owner(m+dm, n+dn, 0)
                if tuple(sorted((a, b))) not in seams or tuple(sorted((b, target))) not in seams:
                    raise ValueError("Translation requests a seam outside the tangent")
                same[[a, b]] = [b, a]
                cross[[b, target]] = [target, b]
        if np.any(same < 0) or np.any(cross < 0):
            raise ValueError("A translation matching leaves a stock unaccounted for")
        routes.append(cross[same])
    return routes


def source_envelope(size):
    """Split one stock along a serpentine A path using an actual B relay between successive A sites."""
    owner, _, edges = tangent(size)
    neighbours = {a: set() for a in range(2*size**2)}
    for a, b in edges:
        neighbours[a].add(b)
        neighbours[b].add(a)
    order = [owner(m, n, 0) for m in range(size)
             for n in (range(size) if m % 2 == 0 else reversed(range(size)))]
    state = np.zeros(2*size**2, dtype=complex)
    state[order[0]] = 1.
    # The programmed phase plate compensates the independently known phase of
    # each partial exchange before imprinting the requested mode.
    plate = np.zeros(len(state))
    carry_phase = 0.
    onsite = KAPPA*(LOADS[WEAK_UP]-LOADS[VACANT])**2 + .5
    for step, (p, q) in enumerate(zip(order, order[1:])):
        bridge, = neighbours[p] & neighbours[q]
        if state[bridge] != 0 or state[q] != 0:
            raise ValueError("A preparation pulse meets a previous deposit")
        # Leave one equal amplitude behind and forward the remaining stock.
        t = 2*acos(1/sqrt(len(order)-step))
        incoming = state[p]*np.exp(-1j*onsite*t)
        state[p], state[bridge] = cos(t/2)*incoming, 1j*sin(t/2)*incoming
        state[q], state[bridge] = state[bridge], state[q]
        plate[p] = -(carry_phase - onsite*t)
        carry_phase += pi/2 - onsite*t
    plate[order[-1]] = -carry_phase
    launched = state*np.exp(1j*plate)
    if not np.allclose(launched[::2], 1/size, atol=1e-10, rtol=0) or np.any(launched[1::2]):
        raise ValueError("The source failed to fill the A sublattice coherently")
    return launched


def prepare(envelope, size, u, v):
    m, n = np.indices((size, size))
    state = envelope.copy()
    state[::2] *= np.exp(1j*tau*((u*m+v*n) % size).ravel()/size)
    return state


def phase_counts(label, state, routes):
    counts = []
    for axis, destinations in enumerate(routes):
        shifted = np.empty_like(state)
        shifted[destinations] = state
        # Project the two path amplitudes onto the X-plus or minus-Y-plus
        # port. Both squared norms include the preparation and readout splitters.
        x_port = (state+shifted)/2
        minus_y_port = (state+1j*shifted)/2
        counts.append([counter(f"{label}/axis{axis}/X", np.vdot(x_port, x_port).real),
                       counter(f"{label}/axis{axis}/-Y", np.vdot(minus_y_port, minus_y_port).real)])
    return counts


def winding_indices(counts, size):
    """Invert only the two quadrature banks on the discrete periodic character grid."""
    x_bounds, y_bounds = map(probability_interval, counts)
    return [i for i in range(size)
            if x_bounds[0] <= (1+cos(tau*i/size))/2 <= x_bounds[1]
            and y_bounds[0] <= (1+sin(tau*i/size))/2 <= y_bounds[1]]


def temporal_counts(label, generator, state, exposures=EXPOSURES):
    clicks = []
    for slot, exposure in enumerate(exposures):
        final = expm_multiply(-1j*exposure*generator, state, traceA=0)
        probability = np.vdot(final[1::2], final[1::2]).real
        if abs(np.vdot(final, final).real - 1) > 1e-11:
            raise ValueError("The material meter lost a trial")
        clicks.append(counter(f"{label}/B/{slot}", probability))
    return clicks


def ordinary_clicks(state, edges):
    """Run the same load reader after ordinary primary sweeps at the two bookings."""
    stocks = ((WEAK_UP, VACANT), (VACANT, WEAK_UP))
    local = np.zeros((2, 2))
    for column, pair in enumerate(stocks):
        term, = repair_terms(*pair)
        if term.collar is not None or term.flux:
            raise ValueError("An ordinary service leaves a distinguishable record")
        local[stocks.index((term.left, term.right)), column] = term.amplitude
    empty, = repair_terms(VACANT, VACANT)
    if (empty.left, empty.right, empty.amplitude, empty.flux, empty.collar) != (VACANT, VACANT, 1, 0, None):
        raise ValueError("A service on the vacant background changes the register")
    # Each matching acts on disjoint site pairs. Grouping by direction makes
    # one complete primary sweep on this periodic chart.
    by_direction = []
    left = np.arange(0, len(state), 2)
    m, n = divmod(left // 2, SIZE)
    for dm, dn in ((0, 0), (0, -1), (-1, 0)):
        right = 2*(((m+dm) % SIZE)*SIZE + (n+dn) % SIZE)+1
        by_direction.append(np.array([left, right]))
    selected = {tuple(sorted(pair)) for pairs in by_direction for pair in pairs.T}
    if selected != set(edges):
        raise ValueError("The ordinary control does not cover the free aperture")
    current = state.copy()
    clicks = []
    for sweep in range(1, max(BOOKINGS)+1):
        for pairs in by_direction:
            current[pairs] = local @ current[pairs]
        if sweep in BOOKINGS:
            clicks.append(counter(f"ordinary/B/{sweep}", np.vdot(current[1::2], current[1::2]).real))
    return clicks


def sine_bands(clicks, exposure, cap):
    """Enumerate both sides of each allowed lobe of sin²(t omega)."""
    a, b = (asin(sqrt(p)) for p in probability_interval(clicks))
    bands = []
    for j in range(ceil(cap*exposure/pi) + 1):
        for left, right in ((j*pi+a, j*pi+b), ((j+1)*pi-b, (j+1)*pi-a)):
            lo, hi = max(0., left/exposure), min(cap, right/exposure)
            if lo <= hi:
                bands.append((lo, hi))
    return bands


def frequency_bands(clicks, exposures, cap):
    allowed = [(0., cap)]
    for count, t in zip(clicks, exposures, strict=True):
        branches = sine_bands(count, t, cap)
        allowed = [(max(a, c), min(b, d)) for a, b in allowed for c, d in branches
                   if max(a, c) <= min(b, d)]
    if not allowed:
        raise ValueError("The two timing banks have no common frequency")
    merged = []
    for a, b in sorted(allowed):
        if merged and a <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(b, merged[-1][1]))
        else:
            merged.append((a, b))
    return merged


def isolated_bond():
    swap = swap_term(WEAK_UP, VACANT)
    if (swap.left, swap.right, swap.flux, swap.amplitude) != (VACANT, WEAK_UP, 0, 1):
        raise ValueError("Single-seam calibration leaves the neutral sector")
    contrast = KAPPA*(LOADS[WEAK_UP] - LOADS[VACANT])**2
    return contrast*np.eye(2) + (np.eye(2)-np.fliplr(np.eye(2)))/2


def translation_calibration(routes):
    """The isolated bond itself supplies the signed quarter-turn reference for both route axes."""
    split = expm(-1j*(pi/2)*isolated_bond())[:, 0]
    inverses = [np.argsort(route) for route in routes]
    rows = []
    for prepared_axis, route in enumerate(routes):
        state = np.zeros(len(route), dtype=complex)
        # Exchange through the common B relay to leave |A0> + i |A1>.
        state[[0, route[0]]] = split
        for sense, pair in ((1, routes), (-1, inverses)):
            counts = phase_counts(f"phase-standard/{prepared_axis}/{sense}", state, pair)
            for axis, (x, y) in enumerate(counts):
                expected_y = .5 + (sense/4 if axis == prepared_axis else 0)
                for observed, expected in ((x, .5), (y, expected_y)):
                    low, high = probability_interval(observed)
                    if not low <= expected <= high:
                        raise ValueError("The route standard misses its signed path calibration")
            rows.append({"prepared_axis": prepared_axis, "route_sense": sense,
                         "translation_plus_clicks": counts})
    return rows


def calibration():
    """A local port hand dates the gates. A separate single seam sets their exchange gain."""
    hand = commission_hand(0, 8, 1, 1/3, np.random.default_rng(855901), subcontacts_per_interval=2)
    stamps = [hand["stamps"][i] for i in (0, *BOOKINGS)]
    scale = hand["pulses_per_reference_interval"]
    times = [elapsed(stamps[0], row)/scale for row in stamps[1:]]
    alias_stamp = hand["stamps"][ALIAS_BOOKING]
    alias_time = elapsed(stamps[0], alias_stamp)/scale
    if tuple(times) != EXPOSURES or alias_time != ALIAS_EXPOSURE:
        raise ValueError("Local dates disagree with the issued exchange exposures")
    bond = isolated_bond()
    counts = [counter(f"reference/B/{i}", abs(expm(-1j*t*bond)[1, 0])**2)
              for i, t in enumerate(EXPOSURES)]
    # The norm of one half-swap off the diagonal is at most one in the chosen exposure units.
    gain, = frequency_bands(counts, times, 1.)
    return {
        "hand_owner": hand["owner"], "hand_calibration_clicks": hand["calibration_clicks"],
        "hand_event_clicks": stamps, "hand_pulses_per_exchange_exposure": scale,
        "elapsed_exposures": times, "single_seam_B_clicks": counts,
        "hand_alias_check_clicks": alias_stamp, "alias_check_exposure": alias_time,
        "single_seam_gain_micro": micro_interval(gain),
    }, times, alias_time, gain


def forecast(spatial_counts, gain):
    """Make the prediction before acquiring any time-bank clicks on a held source."""
    modes = [winding_indices(row, SIZE) for row in spatial_counts]
    if any(len(choices) != 1 for choices in modes):
        raise ValueError("The spatial reader does not identify a unique translation character")
    i, j = (choices[0] for choices in modes)
    u, v = tau*i/SIZE, tau*(j if j <= SIZE//2 else j-SIZE)/SIZE
    b = 2*cos(v/2)
    offset = (u - pi - v/2 + pi) % tau - pi
    lattice_factor = sqrt((1-b)**2 + 4*b*sin(offset/2)**2)
    linear_factor = sqrt((1-b)**2 + b*offset**2)
    prediction = tuple(g*lattice_factor for g in gain)
    continuum = tuple(g*linear_factor for g in gain)
    point = sum(gain)*lattice_factor/2
    return [i, j], prediction, continuum, point


def score(prediction, first_counts, third_count, times, third_time, cap):
    """Test the locked forecast inside the actual allowed lobes of the temporal readout."""
    indices, lattice, continuum, point = prediction
    initial = frequency_bands(first_counts, times, cap)
    if not any(a <= point <= b for a, b in initial):
        raise ValueError("The timed read excludes the forecast under every permitted alias")
    resolved = frequency_bands([*first_counts, third_count], [*times, third_time], cap)
    if len(resolved) != 1:
        raise ValueError("The third clock booking does not resolve a single half-beat interval")
    observed, = resolved
    linear_overlap = max(continuum[0], observed[0]) <= min(continuum[1], observed[1])
    if not observed[0] <= point <= observed[1]:
        raise ValueError("The signed spatial and single-seam calibration banks miss a held temporal read")
    return {"read_winding_indices": indices, "lattice_forecast_micro": micro_interval(lattice),
            "lattice_point_forecast_micro": round(1e6*point),
            "two_booking_bands_micro": [micro_interval(interval) for interval in initial],
            "long_wave_forecast_micro": micro_interval(continuum),
            "temporal_half_beat_micro": micro_interval(observed),
            "long_wave_forecast_overlaps": linear_overlap}


def report():
    clock, times, alias_time, gain = calibration()
    routes = translation_routes(SIZE)
    phase_standard = translation_calibration(routes)
    envelope = source_envelope(SIZE)
    generator = material_generator(SIZE)
    # A common phase drops out of all the single-stock observations.
    centered = generator - eye(generator.shape[0], format="csr")*generator.diagonal()[0]
    settings = [((SIZE//2 + j//2 + d) % SIZE, j) for j in SECTORS for d in OFFSETS]
    settings.append(tuple((-k) % SIZE for k in settings[2]))
    panel = []
    for n, (u, v) in enumerate(settings):
        label = f"release-{n:02}"
        state = prepare(envelope, SIZE, u, v)
        spatial = phase_counts(label, state, routes)
        panel.append((label, state, spatial, forecast(spatial, gain)))
    records = []
    for n, (label, state, spatial, prediction) in enumerate(panel):
        first_counts = temporal_counts(label, centered, state)
        alias_count, = temporal_counts(f"{label}/alias", centered, state, [ALIAS_EXPOSURE])
        decoded = score(prediction, first_counts, alias_count, times, alias_time, 3*gain[1])
        if decoded["read_winding_indices"] != list(settings[n]):
            raise ValueError("The withheld preparation record disagrees with the decoded winding")
        records.append({"bank": label, "translation_plus_clicks": spatial,
                        "B_clicks": first_counts, "alias_check_B_clicks": alias_count, **decoded})

    # A complete location copy on release leaves the uniform mixture of all A owners.
    # Translation symmetry gives the same B probability as a localized A stock.
    localized = np.zeros(centered.shape[0], dtype=complex)
    localized[0] = 1.
    lost_phase = phase_counts("site-copy", localized, routes)
    if any(winding_indices(row, SIZE) for row in lost_phase):
        raise ValueError("The reader assigned a momentum to the position-recorded source")
    copy_clicks = temporal_counts("site-copy", centered, localized)
    alias_copy, = temporal_counts("site-copy/alias", centered, localized, [ALIAS_EXPOSURE])
    _, _, edges = tangent(SIZE)
    ordinary = ordinary_clicks(prepare(envelope, SIZE, *settings[0]), edges)
    return {"cells_per_direction": SIZE, "shots_per_material_bank": SHOTS,
            "source": {"launch_owner": 0, "neutral_uppers": 1, "partial_exchanges": SIZE**2-1,
                       "relay_swaps": SIZE**2-1, "occupied_site_phase_settings": SIZE**2},
            "calibration": clock, "translation_standards": phase_standard, "held_records": records,
            "site_copy_control": {"translation_plus_clicks": lost_phase, "B_clicks": copy_clicks,
                                  "alias_check_B_clicks": alias_copy},
            "ordinary_quiet_control_B_clicks": ordinary}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = report()
    if args.verify:
        if not matches(OUT, result):
            raise SystemExit("The calibrated matter and translation records differ from the receipt")
        print("Verified the independent signed translation and timed neutral-stock records.")
    else:
        print(json.dumps(result, indent=2))
