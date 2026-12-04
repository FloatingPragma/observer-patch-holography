"""Clock and transport of a neutral load on the passive 24-port repeat unit."""

import argparse
from hashlib import sha256
import json
from math import asin, atan2, ceil, floor, log, pi, sqrt, tau
from pathlib import Path

import numpy as np
from scipy.linalg import eigh
from scipy.stats import beta

from model.experiments.joined_seam.replay import VACANT, WEAK_UP
from ...electric import repair_terms
from ..receipts import matches
from . import port_transfer
from .cell_spectrum import INVERSE_REMAINDER


OUT = Path(__file__).with_name("cell-readings.json")
N = 384
K = np.array([2*N//3, N//3])
OFFSETS = ((1, 0), (1, 2), (4, 2), (1, -2))
HAND_TICKS = tuple(2**j for j in range(14))
SHOTS = 2**25
GRID = 2**32
MAX_BANKS = 320
RADIUS = sqrt(log(2*MAX_BANKS/.01)/(2*SHOTS)) + 1/GRID


def counts(name, probabilities):
    """Digitize the cumulative probabilities before issuing a separately seeded bank."""
    cumulative = np.rint(GRID*np.cumsum([0., *probabilities])).astype(np.int64)
    if cumulative[-1] != GRID or min(np.diff(cumulative)) < 0:
        raise ValueError("Incomplete terminal distribution")
    seed = int.from_bytes(sha256(("cell-matter/"+name).encode()).digest()[:16], "big")
    return list(map(int, np.random.default_rng(seed).multinomial(SHOTS, np.diff(cumulative)/GRID)))


def bright(name, contrast):
    probability = (1 + float(contrast))/2
    return counts(name, [probability, 1-probability])[0]


def path_counts(label, target, reference):
    overlap = np.vdot(target, reference)
    return [bright(label+"X", overlap.real), bright(label+"Y", overlap.imag)]


def bonds(board):
    h = np.zeros((24, 24), dtype=complex)
    for cell in (0, 12):
        for i, j in board.internal_edges:
            i, j = cell+i, cell+j
            h[i, i] += 8.5
            h[j, j] += 8.5
            h[i, j] -= .5
            h[j, i] -= .5
    mouths = sorted(p for i, p, _, _ in board.gateways if i == 0)
    if mouths != [0, 2, 8]:
        raise ValueError("Different source mouth triple")
    for i in mouths:
        h[i, i] += 8.5
        h[i+12, i+12] += 8.5
    return h


def block(onsite, u, v):
    h = onsite.copy()
    for i, phase in ((0, 0), (2, u), (8, v)):
        h[i, i+12] = -.5*np.exp(-1j*phase)
        h[i+12, i] = h[i, i+12].conjugate()
    return h


def current(u, v, du, dv):
    j = np.zeros((24, 24), dtype=complex)
    for i, phase, step in ((2, u, du), (8, v, dv)):
        j[i, i+12] = .5j*step*np.exp(-1j*phase)
        j[i+12, i] = j[i, i+12].conjugate()
    return j


def at_corner(onsite):
    corner = tau*K/N
    e, modes = eigh(block(onsite, *corner) - 40*np.eye(24))
    if abs(e[0]-e[1]) > 1e-12 or not (0 < e[0] < 1 < e[2]):
        raise ValueError("The corner filter does not select exactly one doublet")
    return corner, float(e[:2].mean()), modes[:, :2]


def sources(corner, plane, direction):
    # This current and the plane are calibrated only at K. A phase plate
    # changes the translation character while retaining the same 24-port vector.
    j = current(*corner, *direction)
    _, basis = eigh(plane.conj().T @ j @ plane)
    return plane @ basis


def prepare_cell(board, target):
    """Split a single stock on actual cell bonds, then apply the specified port phases."""
    links = [(o+i, o+j) for o in (0, 12) for i, j in board.internal_edges] + [(0, 12)]
    parent = {0: None}
    order = [0]
    for p in order:
        for i, j in links:
            if p not in (i, j):
                continue
            q = i+j-p
            if q not in parent:
                parent[q] = p
                order.append(q)
    if len(order) != 24:
        raise ValueError("The spinor preparation misses physical ports")
    demand = abs(target)**2
    for q in reversed(order[1:]):
        demand[parent[q]] += demand[q]
    state = np.zeros(24, dtype=complex)
    state[0] = 1
    for q in order[1:]:
        p = parent[q]
        if demand[q] == 0:
            continue
        angle = np.arcsin(min(1., np.sqrt(demand[q])/abs(state[p])))
        incident = state[p]*np.exp(-17j*angle)
        state[p], state[q] = np.cos(angle)*incident, 1j*np.sin(angle)*incident
    state *= np.exp(1j*(np.angle(target)-np.angle(state)))
    if np.linalg.norm(state-target) > 2e-10:
        raise ValueError("The 24-port source failed to synthesize its K template")
    return state


def dimer_hand():
    # The first complete transfer on the neutral spectator bond is at pi:
    # energies 8 (even) and 9 (odd) give an exact swap. Count every alternation.
    h = port_transfer.generator(2, [(0, 1)]).toarray()
    if not np.array_equal(h, [[8.5, -.5], [-.5, 8.5]]):
        raise ValueError("Different reference bond")
    position = 0
    stamps = []
    for tick in range(1, HAND_TICKS[-1]+1):
        position = 1-position
        if tick in HAND_TICKS:
            stamps.append([tick, position])
    spectrum, columns = eigh(h)
    controls = []
    for ticks in (.25, .5, 1, 3):
        state = columns @ (np.exp(-1j*pi*ticks*spectrum)*columns[0].conj())
        controls.append([ticks, counts(f"dimer/{ticks}", abs(state)**2)[1]])
    # For tick duration T, the quarter-tick transfer probability is sin²(T/8).
    # The controller's range 0 <= T <= 4*pi selects its increasing branch.
    quarter_clicks = dict(controls)[.25]
    duration = [8*asin(sqrt(p)) for p in binomial_interval(quarter_clicks)]
    if not 0 < duration[0] <= pi <= duration[1] < 3*pi:
        raise ValueError("Quarter-tick counts do not resolve the commissioned dimer scale")
    return {"alternations_and_position": stamps, "calibration_ticks_and_right_clicks": controls,
            "controller_max_exposure_per_tick_in_pi": 4,
            "quarter_clock_exposure_per_tick_nano": nano_bounds(duration)}


def binomial_interval(clicks):
    tail = .01/(2*MAX_BANKS)
    lo = beta.ppf(tail, clicks, SHOTS-clicks+1) if clicks else 0
    hi = beta.ppf(1-tail, clicks+1, SHOTS-clicks) if clicks < SHOTS else 1
    return max(0, lo-1/GRID), min(1, hi+1/GRID)


def slope_calibration(corner, plane):
    spinor = sources(corner, plane, (1, 0))[:, 1]
    eigen, modes = eigh(current(*corner, 1, 0))
    weights = abs(modes.conj().T @ spinor)**2
    plus, minus = weights[eigen > .25].sum(), weights[eigen < -.25].sum()
    bank = counts("directed-mouth-current", [plus, minus, 1-plus-minus])
    a, b = (binomial_interval(x) for x in bank[:2])
    return bank, [(a[0]-b[1])/2, (a[1]-b[0])/2]


def translation_readings(key, spinor, indices):
    bright_counts, identified = [], []
    for axis, k in enumerate(indices):
        samples = np.exp(1j*tau*((np.arange(N)*k) % N)/N)[:, None]*spinor/np.sqrt(N)
        overlap = np.vdot(samples, np.roll(samples, -1, axis=0))
        pair = [bright(f"{key}/T{axis}/X", overlap.real), bright(f"{key}/T{axis}/Y", overlap.imag)]
        measured = 2*np.array(pair)/SHOTS-1
        grid = np.exp(1j*tau*np.arange(N)/N)
        compatible = np.flatnonzero((abs(grid.real-measured[0]) <= 2*RADIUS) &
                                    (abs(grid.imag-measured[1]) <= 2*RADIUS))
        if len(compatible) != 1:
            raise ValueError("Translation readings do not identify a unique spatial phase")
        bright_counts.append(pair)
        identified.append(int(compatible[0]))
    return bright_counts, identified


def phase_interval(readings, failed):
    # A separately measured coarse frequency window has exactly one eigenline.
    # Probability eta outside that window moves the measured phasor by <=2 eta.
    eta = failed/SHOTS + RADIUS
    radius = asin(2*eta + 2*sqrt(2)*RADIUS)
    lo, hi = -1., 1.
    for ticks, (x, y) in zip(HAND_TICKS, readings, strict=True):
        t = pi*ticks
        a = atan2(2*y/SHOTS-1, 2*x/SHOTS-1)
        windings = range(ceil((t*lo-a-radius)/tau), floor((t*hi-a+radius)/tau)+1)
        if len(windings) != 1:
            raise ValueError("Ambiguous signed material frequency at this hand reading")
        angle = a + tau*windings[0]
        lo, hi = max(lo, (angle-radius)/t), min(hi, (angle+radius)/t)
    return lo, hi


def nano_bounds(pair):
    return [floor(pair[0]*1e9), ceil(pair[1]*1e9)]


def spectroscopy(board, onsite, corner, carrier, plane, slope, direction, tick_duration_nano):
    signed = sources(corner, plane, direction)
    signed = np.column_stack([prepare_cell(board, s) for s in signed.T])
    indices = K + direction
    key = f"{direction[0]},{direction[1]}"
    spatial, measured = translation_readings(key, signed[:, 0], indices)
    displacement = np.asarray(measured) - K
    du, dv = displacement
    length = tau/N*sqrt((du-dv/2)**2 + .75*dv**2)
    measured_u, measured_v = tau*np.asarray(measured)/N
    symbol = abs(1+np.exp(-1j*measured_u)+np.exp(-1j*measured_v))
    # Both signed branches share this bound on their magnitudes. Only the
    # translation and current banks supply measured inputs to the forecast.
    remainder = float(INVERSE_REMAINDER)*symbol**2
    forecast = (max(0., slope[0]*symbol-remainder), slope[1]*symbol+remainder)
    u, v = tau*indices/N
    h0 = block(onsite, *corner) - 40*np.eye(24)
    e0, vectors0 = eigh(h0)
    e, vectors = eigh(block(onsite, u, v) - 40*np.eye(24))
    rows = []
    for branch, spinor in enumerate(signed.T):
        sign = (-1, 1)[branch]
        label = f"{key}/{sign}"
        coeff = vectors.conj().T @ spinor
        ref = vectors0.conj().T @ spinor
        band = (e >= 0) & (e < 1) & (sign*(e-carrier) > 0)
        if band.sum() != 1:
            raise ValueError("The sign window contains a different number of lines")
        failed = counts(label+"/window", [sum(abs(coeff[~band])**2), sum(abs(coeff[band])**2)])[0]
        readings = []
        for ticks in HAND_TICKS:
            t = pi*ticks
            # Compare the time-evolved, rephased target to its freely evolved
            # K reference on the other path. All 24 components reach the combiner.
            target = vectors @ (np.exp(-1j*t*(e-carrier))*coeff)
            reference = vectors0 @ (np.exp(-1j*t*(e0-carrier))*ref)
            readings.append(path_counts(f"{label}/{ticks}/", target, reference))
        interval = phase_interval(readings, failed)
        if not interval[0] <= e[band][0]-carrier <= interval[1] or interval[0]*interval[1] <= 0:
            raise ValueError("Clock fails to resolve the signed line")
        observed = sorted(sign*bound for bound in interval)
        if max(forecast[0], observed[0]) > min(forecast[1], observed[1]):
            raise ValueError("Held clock and spatial forecast disagree")
        nominal = nano_bounds(interval)
        # Reconstruct radians per exposure from the measured phase per tick.
        # Both deposited endpoints carry a factor of 10^9, which cancels.
        calibrated = [pi*f/t for f in nominal for t in tick_duration_nano]
        rows.append({"branch": sign, "coarse_window_failures": failed,
                     "XY_bright_by_dimer_tick": readings, "signed_frequency_nano": nominal,
                     "measured_clock_signed_frequency_nano": nano_bounds((min(calibrated), max(calibrated)))})
    return {"translation_XY_bright": spatial, "measured_indices": measured,
            "linear_cone_prediction_nano": nano_bounds(np.asarray(slope)*length),
            "mouth_symbol_prediction_nano": nano_bounds(np.asarray(slope)*symbol),
            "finite_magnitude_prediction_nano": nano_bounds(forecast),
            "signed_clock": rows}


def packet(board, onsite, corner, carrier, plane):
    """Read the real cell load after releasing a longitudinal envelope on the transverse K strip."""
    m = np.arange(N)
    centered = (m+N//2) % N-N//2
    offsets = (m - K[0] + N//2) % N - N//2
    # The momentum standard deviation of the initial load distribution is two bins.
    envelope = np.exp(-(offsets-10.)**2/16)
    envelope /= np.linalg.norm(envelope)
    spinors = sources(corner, plane, (1, 0))
    spinors = np.column_stack([prepare_cell(board, s) for s in spinors.T])
    output = np.empty((N, 24, 2), dtype=complex)
    exposure = pi*1024
    for mode in m:
        e, vectors = eigh(block(onsite, tau*mode/N, corner[1])-40*np.eye(24))
        output[mode] = envelope[mode]*((vectors*np.exp(-1j*exposure*(e-carrier))) @
                                       (vectors.conj().T @ spinors))
    after = np.sum(abs(np.fft.ifft(output, axis=0, norm="ortho"))**2, axis=1)
    before = abs(np.fft.ifft(envelope, norm="ortho"))**2
    for a, b in ((WEAK_UP, VACANT), (VACANT, WEAK_UP), (VACANT, VACANT)):
        term, = repair_terms(a, b)
        if (term.left, term.right, term.collar, term.flux, term.amplitude) != (a, b, None, 0, 1):
            raise ValueError("Ordinary primary control changes the neutral marker")
    rows = []
    order = np.argsort(centered)
    columns = centered[order]
    domains = (columns < -3, abs(columns) <= 3, columns > 3)
    for label, loads in (("released_lower", after[:, 0]), ("released_upper", after[:, 1]),
                         ("ordinary_quiet", before)):
        bank = np.array(counts("packet/"+label, loads[order]))
        nonzero = np.flatnonzero(bank)
        first, last = nonzero[0], nonzero[-1]
        rows.append({"setting": label, "left_center_right_counts": [int(sum(bank[d])) for d in domains],
                     "first_nonempty_column": int(columns[first]),
                     "column_counts_through_last_nonempty": bank[first:last+1].tolist(),
                     "observed_mean_column": round(float(columns@bank/SHOTS), 5),
                     "expected_mean_column": round(float(centered@loads), 5) or 0.,
                     "probability_at_abs_column_ge_150": round(float(loads[abs(centered) >= 150].sum()), 10)})
    return {"transverse_index": int(K[1]), "launch_central_longitudinal_index": int(K[0]+10),
            "exposure_in_dimer_ticks": 1024, "terminal": rows}


def result():
    board = port_transfer.port_board()
    onsite = bonds(board)
    corner, carrier, plane = at_corner(onsite)
    clicks, slope = slope_calibration(corner, plane)
    reference = prepare_cell(board, sources(corner, plane, (1, 0))[:, 0])
    h0 = block(onsite, *corner) - 40*np.eye(24)
    if np.linalg.norm(h0 @ reference - carrier*reference) > 1e-12:
        raise ValueError("The reference is outside the stationary corner doublet")
    # The reference stays fixed in the carrier frame. Evolve the other arm
    # through all 24 components, then calibrate both analyzer quadratures.
    e, modes = eigh(h0)
    target = modes @ (np.exp(-1j*pi*HAND_TICKS[-1]*(e-carrier)) * (modes.conj().T @ reference))
    hand = dimer_hand()
    dimer_banks = len(hand["calibration_ticks_and_right_clicks"])
    marginals = 2 + len(OFFSETS)*(4 + 2*(1 + 2*len(HAND_TICKS))) + 4 + dimer_banks + 3*4
    if marginals > MAX_BANKS:
        raise ValueError("Registered comparison exceeds the simultaneous confidence budget")
    return {"chart_manifest_sha256": port_transfer.MANIFEST_SHA, "source_owner": board.offsets[0],
            "period": N, "K_indices": K.tolist(), "mouths_same_minus_m_minus_n": [0, 2, 8],
            "shots_per_bank": SHOTS, "uniform_draw_bins": GRID, "confidence_marginals": marginals,
            "reference_dimer": hand,
            "K_current_positive_negative_zero": clicks, "calibrated_cone_slope_nano": nano_bounds(slope),
            "same_K_arms_longest_XY_bright": path_counts("same-", target, reference),
            "quarter_turn_reference_XY_bright": path_counts("quarter-turn-", target, 1j*reference),
            "held": [spectroscopy(board, onsite, corner, carrier, plane, slope, d,
                                  hand["quarter_clock_exposure_per_tick_nano"]) for d in OFFSETS],
            "strip_packet": packet(board, onsite, corner, carrier, plane)}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    record = result()
    if args.verify:
        if not matches(OUT, record):
            raise SystemExit("Different passive cell wave readings")
        print("Verified signed cell-wave clocks, independent translations and opposite packet arrivals.")
    else:
        print(json.dumps(record, indent=2))
