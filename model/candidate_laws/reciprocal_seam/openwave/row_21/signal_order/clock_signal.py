"""Carry a material clock across the disputed physical gateway and compare it at reunion."""

import argparse
from hashlib import sha256
from itertools import combinations, product
import json
from math import asin, atan2, atanh, ceil, floor, hypot, log, pi, sqrt, tau
from pathlib import Path

import numpy as np
from scipy.linalg import expm
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import expm_multiply
from scipy.stats import beta

from model.executable_model.carrier import CELL_SEAMS
from model.experiments.joined_seam.replay import KAPPA, LOADS, VACANT, WEAK_UP
from ....electric import CHARGE_THIRDS, repair_terms, swap_term
from ...receipts import matches
from . import chart

OUT = Path(__file__).with_name("clock-signal.json")
SENDER, RECEIVER = 1597151117, 1597151114
SHOTS = 2**20
GRID = 2**32
BANK_LIMIT = 256
RADIUS = sqrt(log(2*BANK_LIMIT/.01)/(2*SHOTS)) + .5/GRID
LIMIT = 16*pi
HOLD = pi/3


def geometry():
    rows = chart.load_chart()
    triangles = [triple for triple in combinations(range(12), 3)
                 if all(pair in CELL_SEAMS for pair in combinations(triple, 2))]
    chips = []
    for cell, (station, peer) in enumerate(((SENDER, RECEIVER), (RECEIVER, SENDER))):
        row = rows[station]
        slot = row["neighbors"].index(peer)
        if row["ranks"][slot] != 43:
            raise ValueError("The disputed gateway is not bilaterally enrolled at rank 43")
        mouth = row["ports"][slot]
        triangle = next(t for t in triangles if mouth in t)
        data = (mouth, *(i for i in triangle if i != mouth))
        spectator = next(t for t in triangles if set(t).isdisjoint(data))
        chips.append(tuple(tuple(12*cell+i for i in ports) for ports in (data, spectator)))
    return chips


def hamiltonian(edges, size=24):
    """One neutral stock and vacancies on the selected native bonds."""
    h = np.zeros((size, size))
    for a, b in edges:
        contrast = KAPPA*(LOADS[WEAK_UP]-LOADS[VACANT])**2
        h[a, a] += contrast + .5
        h[b, b] += contrast + .5
        h[a, b] -= .5
        h[b, a] -= .5
    return h


def transport(source, destination):
    a, b, c = source
    x, y, z = destination
    # Each mixed-bond full pulse takes pi. The two local swaps in a layer are disjoint.
    layers = [[(a, x)], [(a, b), (x, y)], [(a, x)], [(a, c), (x, z)], [(a, x)]]
    return [(bonds, pi) for bonds in layers], (y, z, x)


def clock_basis(layout):
    """Two independent clock preparations on the same three physical stores."""
    if layout == "triangle":
        bonds = [(0, 1), (1, 2), (0, 2)]
        ground = np.ones(3)/sqrt(3)
        excited = np.array([1., -1., 0.])/sqrt(2)
    elif layout == "path":
        bonds = [(0, 1), (1, 2)]
        ground_energy = (51-sqrt(297))/4
        ground = np.array([1., 17-2*ground_energy, 1.])
        ground /= np.linalg.norm(ground)
        excited = np.array([1., 0., -1.])/sqrt(2)
    else:
        raise ValueError("Unknown hand preparation")
    h = hamiltonian(bonds, 3)
    gap = excited@h@excited - ground@h@ground
    for mode in (ground, excited):
        if np.linalg.norm(h@mode - (mode@h@mode)*mode) > 1e-12:
            raise ValueError("The declared clock mode is not stationary on this chip")
    return bonds, ground, excited, gap


class Banks:
    def __init__(self):
        self.issued = set()

    def clicks(self, key, probability):
        if key in self.issued or len(self.issued) == BANK_LIMIT or not -1e-10 <= probability <= 1+1e-10:
            raise ValueError("Invalid or unregistered receiver bank")
        self.issued.add(key)
        seed = int.from_bytes(sha256(("rank-43-clock/"+key).encode()).digest()[:16], "big")
        rng = np.random.default_rng(seed)
        threshold = round(np.clip(probability, 0, 1)*GRID)
        return int(np.count_nonzero(rng.integers(0, GRID, size=SHOTS, dtype=np.uint32) < threshold))


def evolve(state, bonds, duration):
    # All bonds incident on the prepared stock carry the diagonal contrast as well as exchange.
    if not bonds:
        return state
    active = sorted({v for pair in bonds for v in pair})
    relative = [(active.index(a), active.index(b)) for a, b in bonds]
    unitary = expm((-1j*duration)*hamiltonian(relative, len(active)))
    output = state.copy()
    output[active] = unitary @ state[active]
    return output


def candidates(clicks, gap, radius=RADIUS):
    x, y = 2*np.array(clicks)/SHOTS-1
    coordinate_error = 2*radius
    # A two-mode clock has unit visibility. These are the minimum and maximum
    # distances to the origin within the two measured coordinate intervals.
    nearest = hypot(max(0., abs(x)-coordinate_error), max(0., abs(y)-coordinate_error))
    farthest = hypot(abs(x)+coordinate_error, abs(y)+coordinate_error)
    if not nearest <= 1 <= farthest:
        raise ValueError("Clock quadratures exclude a unit-visibility hand")
    angle = atan2(y, x)
    error = asin(sqrt(2)*coordinate_error)
    return [(max(0., (angle+k*tau-error)/gap), min(LIMIT, (angle+k*tau+error)/gap))
            for k in range(ceil((-angle-error)/tau), floor((LIMIT*gap-angle+error)/tau)+1)]


def elapsed_interval(readings, radius=RADIUS):
    possible = [(0., LIMIT)]
    for gap, xy in readings:
        lines = candidates(xy, gap, radius)
        possible = [(max(a, c), min(b, d)) for (a, b), (c, d) in product(possible, lines)
                    if max(a, c) <= min(b, d)]
    if len(possible) != 1:
        raise ValueError("The two material frequencies fail to resolve the elapsed reading")
    lo, hi = possible[0]
    return [floor(lo*1e6), ceil(hi*1e6)]


def read_clock(banks, name, start, end, schedule):
    """Every comparison obtains two quadratures per gap on independent releases."""
    readings = []
    for layout in ("triangle", "path"):
        edges, g, e, gap = clock_basis(layout)
        state = np.zeros(24, complex)
        state[list(start)] = (g+e)/sqrt(2)
        for bonds, duration in schedule(edges):
            state = evolve(state, bonds, duration)
        received = state[list(end)]
        if abs(np.linalg.norm(received)-1) > 2e-12:
            raise ValueError("A clock arm misses the receiver's three labelled stores")
        xy = [banks.clicks(f"{name}/{layout}/{key}", abs(np.vdot(analyzer, received))**2)
              for key, analyzer in (("x", (g+e)/sqrt(2)), ("y", (g-1j*e)/sqrt(2)))]
        readings.append((gap, xy))
    return {"triangle_and_path_XY_clicks": [xy for _, xy in readings],
            "elapsed_micro": elapsed_interval(readings)}


def hold(ports, edges, duration):
    return [(ports[i], ports[j]) for i, j in edges], duration


def stationary(banks, key, ports, duration):
    return read_clock(banks, key, ports, ports, lambda edges: [hold(ports, edges, duration)])


def echo(banks, name, source, partner, hand, remote_hand):
    a, b, store = source[0], partner[0], partner[1]
    gate = [(a, b)]
    initial = np.eye(24, dtype=complex)[:, a]
    arrival = evolve(initial, gate, pi)
    banks_by_arm = {}
    for label, launched, turn in (("return", arrival, []), ("capture", arrival, [(b, store)]),
                                  ("vacant", np.zeros_like(initial), [])):
        # A receiver local swap can withhold the returning mark without changing the last gateway pulse.
        completed = evolve(evolve(launched, turn, pi), gate, pi)
        banks_by_arm[label] = [banks.clicks(f"{name}/{label}/{port}", abs(completed[port])**2)
                               for port in (a, store)]
    clock = stationary(banks, name+"/roundtrip", hand, 3*pi)
    delay = stationary(banks, name+"/reply", remote_hand, pi)
    rt, rd = clock["elapsed_micro"], delay["elapsed_micro"]
    return {"mouth_receipt": banks.clicks(name+"/arrival", abs(arrival[b])**2),
            "sender_and_capture_store_clicks": banks_by_arm,
            "round_trip": clock, "turnaround": delay,
            "half_round_trip_less_delay_micro": [floor((rt[0]-rd[1])/2), ceil((rt[1]-rd[0])/2)]}


def moving(banks, chips):
    (source, stay), (destination, remote) = chips
    outward, mapped = transport(source, destination)
    inward = list(reversed(outward))

    def itinerary(edges):
        return [*outward, hold(mapped, edges, HOLD), *inward]

    return {
        "at_departure": stationary(banks, "departure", source, 0),
        "at_far_arrival": read_clock(banks, "arrival", source, mapped, lambda edges: outward),
        "at_far_reply": read_clock(banks, "far-reply", source, mapped,
                                   lambda edges: [*outward, hold(mapped, edges, HOLD)]),
        "at_reunion": read_clock(banks, "reunion", source, source, itinerary),
        "stayed_at_home": stationary(banks, "home-continuous", stay, 10*pi+HOLD),
        "parked_duty_control": read_clock(banks, "home-duty", stay, stay,
                                         lambda edges: [([], 5*pi), hold(stay, edges, HOLD), ([], 5*pi)]),
        "outward_clock": stationary(banks, "outward-clock", stay, 5*pi),
        "inward_clock": stationary(banks, "inward-clock", remote, 5*pi),
        "turn_clock": stationary(banks, "turn-clock", remote, HOLD),
    }


def paired_generator(pairs, index, bonds):
    """Native contrast and swap on every pair of occupied ports."""
    diag = np.zeros(len(pairs))
    rows, cols = [], []
    for col, word in enumerate(pairs):
        occupied = set(word)
        for a, b in bonds:
            if (a in occupied) != (b in occupied):
                diag[col] += KAPPA*(LOADS[WEAK_UP]-LOADS[VACANT])**2 + .5
                dest = tuple(sorted(occupied.symmetric_difference((a, b))))
                rows.append(index[dest])
                cols.append(col)
    ix = np.arange(len(pairs))
    return coo_matrix((np.r_[diag, np.full(len(rows), -.5)], (np.r_[ix, rows], np.r_[ix, cols])),
                      shape=(len(ix), len(ix))).tocsr()


def joint_reunion(chips):
    """Run two identical uppers together. Count both local outcomes on every copy."""
    (source, stay), (destination, _) = chips
    outward, far = transport(source, destination)
    pairs = list(combinations(range(24), 2))
    index = {word: i for i, word in enumerate(pairs)}
    reading_ports = np.array([[index[tuple(sorted((p, q)))] for q in stay] for p in source])
    observations = []
    moved_hand, fixed_hand = [], []
    for layout in ("triangle", "path"):
        bonds, g, e, gap = clock_basis(layout)
        opening = (g+e)/sqrt(2)
        state = np.zeros(len(pairs), dtype=complex)
        state[reading_ports] = np.outer(opening, opening)
        stationary_bonds, _ = hold(stay, bonds, HOLD)
        stages = [*outward, hold(far, bonds, HOLD), *reversed(outward)]
        for active, duration in stages:
            h = paired_generator(pairs, index, [*active, *stationary_bonds])
            state = expm_multiply((-1j*duration)*h, state)
        outputs = state[reading_ports]
        if abs(np.linalg.norm(outputs)-1) > 5e-12:
            raise ValueError("The pair of arrived clock stores lost a stock")
        histograms = []
        for axis, phase in (("x", 1.), ("y", -1j)):
            analyzers = np.column_stack(((g+phase*e)/sqrt(2), (g-phase*e)/sqrt(2)))
            probabilities = (abs(analyzers.conj().T @ outputs @ analyzers.conj())**2).ravel()
            if abs(sum(probabilities)-1) > 5e-12:
                raise ValueError("A reunion analyzer has an uncounted outcome")
            seed = int.from_bytes(sha256(f"paired-reunion/{layout}/{axis}".encode()).digest()[:16], "big")
            draws = np.random.default_rng(seed).integers(0, GRID, size=SHOTS, dtype=np.uint32)
            cuts = np.rint(np.cumsum(probabilities)*GRID).astype(np.int64)
            histograms.append(np.bincount(np.searchsorted(cuts[:-1], draws, side="right"), minlength=4).tolist())
        observations.append({"layout": layout, "X_both_bright_dark_order": histograms[0],
                             "Y_both_bright_dark_order": histograms[1]})
        moved_hand.append((gap, [row[0]+row[1] for row in histograms]))
        fixed_hand.append((gap, [row[0]+row[2] for row in histograms]))
    # A marginal made of two disjoint CDF bins has at most two bins of grid error.
    radius = RADIUS+2/GRID
    return {"two_stock_dimension": len(pairs), "panels": observations, "clock_marginals": 8,
            "transported_elapsed_micro": elapsed_interval(moved_hand, radius),
            "stationary_elapsed_micro": elapsed_interval(fixed_hand, radius)}


def passive_front(banks, a, b):
    # The physical path crosses two internal bonds and the same enrolled gateway.
    path = (a[1], a[0], b[0], b[1])
    bonds = list(zip(path, path[1:]))
    settings = ((0, 1), (1, 4), (1, 2), (1, 1))
    cases = []
    for num, den in settings:
        t = pi*num/den
        row, intervals = [], []
        for tag, src, dst in (("forward", path[0], path[-1]), ("reverse", path[-1], path[0])):
            initial = np.eye(24, dtype=complex)[:, src]
            free = evolve(initial, bonds, t)
            gated = evolve(initial, bonds[::2], t)
            clicks = [banks.clicks(f"front/{tag}/{num}/{den}/{arm}", abs(state[dst])**2)
                      for arm, state in (("simultaneous", free), ("single-layer", gated))]
            row.append(clicks)
            n = clicks[0]
            tail = .01/(2*BANK_LIMIT)
            lo = beta.ppf(tail, n, SHOTS-n+1) if n else 0.
            hi = beta.ppf(1-tail, n+1, SHOTS-n) if n < SHOTS else 1.
            intervals.append([floor(max(0., lo-.5/GRID)*1e9), ceil(min(1., hi+.5/GRID)*1e9)])
        cases.append({"exposure_in_pi": [num, den], "forward_reverse_full_and_gated": row,
                      "simultaneous_probability_bounds_nano": intervals})
    return cases


def forecast(outward, inward, hold_time, radar):
    # Uniform timelike legs at the radar range in light-travel-time units; elapsed times in microunits.
    low, high = map(float, hold_time)
    for leg in (outward, inward):
        low += sqrt(leg[0]**2-radar[1]**2)
        high += sqrt(leg[1]**2-radar[0]**2)
    return [floor(low), ceil(high)]


def result():
    for pair in ((WEAK_UP, VACANT), (VACANT, WEAK_UP), (VACANT, VACANT)):
        idle, = repair_terms(*pair)
        crossed = swap_term(*pair)
        if ((idle.left, idle.right, idle.flux, idle.collar, idle.amplitude) != (*pair, 0, None, 1)
                or (crossed.left, crossed.right, crossed.flux, crossed.collar, crossed.amplitude)
                != (*reversed(pair), 0, None, 1) or CHARGE_THIRDS[WEAK_UP] != CHARGE_THIRDS[VACANT]):
            raise ValueError("The neutral aperture has a different material action")
    chips = geometry()
    banks = Banks()
    echoes = [echo(banks, label, data, other, hand, far_hand)
              for label, ((data, hand), (other, far_hand)) in
              zip(("forward", "reverse"), (chips, list(reversed(chips))), strict=True)]
    journey = moving(banks, chips)
    shared = joint_reunion(chips)
    radar = [max(row["half_round_trip_less_delay_micro"][0] for row in echoes),
             min(row["half_round_trip_less_delay_micro"][1] for row in echoes)]
    if radar[0] > radar[1]:
        raise ValueError("The reciprocal clocks disagree on the surveyed echo interval")
    legs = [journey[key]["elapsed_micro"] for key in ("outward_clock", "inward_clock", "turn_clock")]
    benchmark = forecast(*legs, radar)
    speeds = [[radar[0]/leg[1], radar[1]/leg[0]] for leg in legs[:2]]
    speed = [max(v[0] for v in speeds), min(v[1] for v in speeds)]
    if not 0 < speed[0] <= speed[1] < 1:
        raise ValueError("The reciprocal uniform-leg fits disagree")
    control = journey["parked_duty_control"]["elapsed_micro"]
    observed = shared["transported_elapsed_micro"]
    if max(control[0], observed[0]) > min(control[1], observed[1]) or observed[1] >= benchmark[0]:
        raise ValueError("The clock controls no longer distinguish the reunion hypotheses")
    front = passive_front(banks, chips[0][0], chips[1][0])
    total = len(banks.issued)+shared["clock_marginals"]
    if total > BANK_LIMIT:
        raise ValueError("The reunion marginals exceed the joint confidence budget")
    return {"manifest_sha256": json.loads(chart.REGISTER.read_bytes())["manifest_sha256"],
            "stations": [SENDER, RECEIVER], "gateway_rank": 43,
            "data_and_spectator_ports_by_station": [[[v%12 for v in p] for p in station] for station in chips],
            "shots_per_bank": SHOTS, "registered_marginals": total,
            "simultaneous_99_probability_radius_nano": ceil(RADIUS*1e9),
            "elapsed_read_domain_max_in_pi": 16, "echoes": echoes, "journey": journey,
            "joint_reunion": shared,
            "uniform_radar_leg_speed_over_echo_speed_micro": [floor(speed[0]*1e6), ceil(speed[1]*1e6)],
            "uniform_radar_leg_rapidity_micro": [floor(atanh(speed[0])*1e6), ceil(atanh(speed[1])*1e6)],
            "uniform_radar_leg_reunion_micro": benchmark,
            "passive_early_arrivals": front}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    record = result()
    if args.verify:
        if not matches(OUT, record):
            raise SystemExit("Different rank-43 material clock readings")
        print("Verified both echo ranges, the transported clock and the passive first arrivals.")
    else:
        print(json.dumps(record, indent=2))
