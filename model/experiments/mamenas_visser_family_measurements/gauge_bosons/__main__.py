"""Trace source labels through two native seam bookings and a calibrated exchange control."""
from __future__ import annotations

import argparse
from itertools import product
import json
from pathlib import Path
import re

import numpy as np

from model.candidate_laws.interval_echo.clock import material_replay
from model.candidate_laws.mamenas_visser import candidate as law
from model.executable_model import federation
from model.experiments.interval_echo_clock.publication import SCHEDULE
from model.experiments.mamenas_visser.clock_bridge import SEEDS
from model.experiments.mamenas_visser_defect_catalogue.particle_search import colour_and_nucleons as colour
from model.experiments.mamenas_visser_defect_catalogue.particle_search.observer_histories import swap_counts

RECEIPT = Path(__file__).with_name("results.json")
SEED = 391672
BOOKING_SHOTS = 131072
TERMINAL_SHOTS = 262144
ALPHA = .01
EXCHANGE = .5
RAILS = ((0, 5, 4), (1, 8, 3))
COLLAR = ((0, 11), (1, 9), (5, 11), (8, 6), (4, 11), (3, 9))
UNIFORM = np.eye(3) / 3
BASIS_PAIRS = [np.kron(left, right) for left, right in product(colour.AXES, repeat=2)]


def tags():
    # Calibrated directions for the prior native weak-transition and polarization probes.
    turn = law.seam_kraus((0, 1), np.sqrt(4/3))[0][:3, :3].real
    axis = np.array([turn[2, 1]-turn[1, 2], turn[0, 2]-turn[2, 0], turn[1, 0]-turn[0, 1]])
    axis /= np.linalg.norm(axis)
    x = np.cross(axis, np.eye(3)[np.argmin(abs(axis))])
    x /= np.linalg.norm(x)
    y = np.cross(axis, x)
    circular = (x + 1j*y) / np.sqrt(2)
    pure = colour.density
    cases = {"photon": (pure(circular), pure(circular.conj())),
             "W_signed_tags": (pure(turn @ x), pure(turn @ y)),
             "Z_vector_tag": (pure(axis), pure(turn @ x))}
    for name, vector in sorted(colour.pair_modes().items()):
        if name.startswith("g"):
            rho = pure(vector)
            cases[name] = (rho, np.diag(rho.diagonal()))
    return cases


def marginals(rho):
    if rho.shape == (3, 3):
        return [rho]
    pair = rho.reshape(3, 3, 3, 3)
    return [np.trace(pair, axis1=1, axis2=3), np.trace(pair, axis1=0, axis2=2)]


def material(rho, collar_sector):
    data = {p for rail in RAILS for p in rail}
    stocks = [law.SECTORS[0 if p in data else collar_sector]/3 for p in range(12)]
    for rail, reduced in zip(RAILS, marginals(rho)):
        stocks[rail[0]] = np.pad(reduced, ((0, 3), (0, 3)))
    return stocks


def native_bookings(pair, collar_sector, rng):
    """The on/off comparison uses the same draws from equal independent-stock SWAP laws."""
    stocks = [material(rho, collar_sector) for rho in pair]
    schedule, public = [], []
    for tick in (1, 2):
        hops = [rail[tick-1:tick+1] for rail in RAILS]
        for edge in (*COLLAR, *hops):
            a, b = edge
            means = []
            for bank in stocks:
                left, right = bank[a], bank[b]
                means.append([law.probability(left, left), law.probability(right, right),
                              law.probability(left, right)])
            np.testing.assert_allclose(means[0], means[1], atol=2e-12, rtol=0)
            aa, bb, ab = swap_counts(stocks[0][a], stocks[0][b], rng, BOOKING_SHOTS)
            phi = np.clip(2*(aa+bb-2*ab)/BOOKING_SHOTS, 0, 2)
            ops = law.seam_kraus(edge, np.sqrt(phi))
            for bank in stocks:
                bank[a], bank[b] = (law.channel(ops, bank[p]) for p in (a, b))
            schedule.append((edge, ops[0][:3, :3], edge in hops))
            public.append([a, b, aa, bb, ab])
    return schedule, public


def paths(schedule, exchange):
    """Enumerate the actual stay/swap coin decisions; a branch transports the originating tag and its frame."""
    branches = [(1., list(range(12)), [np.eye(3) for _ in range(12)])]
    for (a, b), turn, is_hop in schedule:
        next_branches = []
        for weight, origins, frames in branches:
            turned = frames.copy()
            turned[a], turned[b] = turn @ frames[a], turn @ frames[b]
            if not is_hop or exchange == 0.:
                next_branches.append((weight, origins, turned))
                continue
            if exchange < 1.:
                next_branches.append((weight*(1-exchange), origins, turned))
            carried, swapped = turned.copy(), origins.copy()
            carried[a], carried[b] = turned[b], turned[a]
            swapped[a], swapped[b] = origins[b], origins[a]
            next_branches.append((weight*exchange, swapped, carried))
        branches = next_branches
    return branches


def receiver(rho, ports, branches, analyzer_frames):
    reduced = marginals(rho)
    result = np.zeros_like(rho, dtype=complex)
    for weight, origins, frames in branches:
        seen = [origins[p] == RAILS[i][0] for i, p in enumerate(ports)]
        if all(seen):
            partial = rho
        elif len(ports) == 1:
            partial = UNIFORM
        else:
            parts = [reduced[i] if present else UNIFORM for i, present in enumerate(seen)]
            partial = np.kron(*parts)
        turns = [analyzer_frames[p].conj().T @ frames[p] for p in ports]
        basis = turns[0] if len(ports) == 1 else np.kron(*turns)
        result += weight * (basis @ partial @ basis.conj().T)
    if abs(result.trace()-1) > 2e-12:
        raise ArithmeticError("Incomplete receiver outcomes")
    return result


def trial_banks(rho, source, name, weights, rng):
    if rho.shape == (3, 3):
        prob = float(np.trace(source @ rho).real)
        hits = int(rng.binomial(TERMINAL_SHOTS, np.clip(prob, 0, 1)))
        return [hits, TERMINAL_SHOTS-hits], hits/TERMINAL_SHOTS
    counts = []
    for basis in BASIS_PAIRS:
        prob = np.maximum(0., np.diag(basis.conj().T @ rho @ basis).real)
        if abs(prob.sum()-1.) > 1e-10:
            raise ValueError("Invalid product-basis frequencies")
        counts.append(rng.multinomial(TERMINAL_SHOTS, prob/prob.sum()).tolist())
    return counts, float((np.array(counts)*weights[name]).sum()/TERMINAL_SHOTS)


def read_comparison(name, pair, ports, branches, frame, weights, comparisons, rng):
    records, exact, estimates = [], [], []
    for launch in pair:
        visible = receiver(launch, ports, branches, frame)
        exact.append(float(np.trace(pair[0] @ visible).real))
        histograms, estimate = trial_banks(visible, pair[0], name, weights, rng)
        records.append(histograms)
        estimates.append(estimate)
    span_squared = np.sum(np.ptp(weights[name], axis=1)**2) if name in weights else 1.
    # The difference of two independent estimates has twice the sum of squared outcome ranges.
    radius = float(np.sqrt(span_squared*np.log(2*comparisons/(ALPHA/2))/TERMINAL_SHOTS))
    difference = estimates[0]-estimates[1]
    interval = [float(np.floor(1e8*(difference-radius))/1e8), float(np.ceil(1e8*(difference+radius))/1e8)]
    return {"on_off_counts": records, "on_off_estimates": np.round(estimates, 9).tolist(),
            "difference": round(difference, 9), "simultaneous_interval": interval,
            "exact_difference": round(exact[0]-exact[1], 9)}


def clock_records(seed):
    publication = material_replay(federation(0), SCHEDULE, seed=seed)
    bits = [int(e["tick"]) for e in publication["local_events"]]
    if sum(bits) != publication["reunion"]["traveller"]:
        raise ValueError("Clock disagrees at reunion")
    stop = [i for i, bit in enumerate(bits) if bit][1]
    return bits[:stop+1]


def effort(public, blank, radius):
    """Use the raw SWAP estimate for host subtraction and the clipped estimate for the actual service."""
    def raw(rows):
        return np.array([2*(aa+bb-2*ab)/BOOKING_SHOTS for _, _, aa, bb, ab in rows])

    source, background = raw(public), raw(blank)
    excess = float(np.sum(source-background)/2)
    return {"sum_booked_mismatch_per_tick": float(np.clip(source, 0, 2).sum()/2),
            "nonzero_bookings": int(np.count_nonzero(source > 0)),
            "unclipped_mismatch_per_tick": float(source.sum()/2),
            "blank_unclipped_mismatch_per_tick": float(background.sum()/2),
            "host_subtracted_mismatch_per_tick": excess,
            "host_subtracted_simultaneous_interval": [float(np.floor(1e8*(excess-radius))/1e8),
                                                       float(np.ceil(1e8*(excess+radius))/1e8)]}


def run():
    probes, weights = tags(), colour.pair_weights()
    comparisons = len(probes)*2*len(SEEDS)*5
    releases = len(probes)*2*len(SEEDS)
    # Range squares for source minus blank, sixteen visits, three independent banks with
    # weights 2,2,-4, divided by the square of the two-tick duration.
    effort_radius = np.sqrt((2*16*24/4)*np.log(2*releases/(ALPHA/2))/(2*BOOKING_SHOTS))
    labs = []
    for index, lab_seed in enumerate(np.random.SeedSequence(SEED).spawn(len(SEEDS))):
        booking_seed, terminal_seed, blank_seed = lab_seed.spawn(3)
        bookings = np.random.default_rng(booking_seed)
        detectors = np.random.default_rng(terminal_seed)
        blank_rng = np.random.default_rng(blank_seed)
        rows = []
        for collar_sector in (0, 1):
            for name, pair in probes.items():
                schedule, public = native_bookings(pair, collar_sector, bookings)
                _, blank = native_bookings((UNIFORM, UNIFORM), collar_sector, blank_rng)
                active = RAILS[:len(marginals(pair[0]))]
                appointments = {}
                for ticks in (1, 2):
                    prefix = schedule[:ticks*(len(COLLAR)+len(RAILS))]
                    bare = paths(prefix, 0.)
                    dest = [rail[ticks] for rail in active]
                    local_frame, transport_frame = bare[0][2], paths(prefix, 1.)[0][2]
                    if ticks == 2:
                        appointments["source"] = read_comparison(
                            name, pair, [rail[0] for rail in active], bare, local_frame, weights, comparisons, detectors)
                    for arm, parts in (("native", bare), ("exchange", paths(prefix, EXCHANGE))):
                        appointments[f"{arm}_{ticks}"] = read_comparison(
                            name, pair, dest, parts, transport_frame, weights, comparisons, detectors)
                ideal = appointments["source"]["exact_difference"]
                for ticks in (1, 2):
                    expected = ideal * EXCHANGE**(ticks*len(active))
                    if (appointments[f"native_{ticks}"]["exact_difference"] != 0 or
                            abs(appointments[f"exchange_{ticks}"]["exact_difference"]-expected) > 1e-9):
                        raise ArithmeticError("Implementation disagrees with the finite path transfer law")
                rows.append({"tag": name, "collar_sector": collar_sector, "bookings_a_b_aa_bb_ab": public,
                             "blank_bookings_a_b_aa_bb_ab": blank, "effort": effort(public, blank, effort_radius),
                             "appointments": appointments})
        labs.append({"clock_seed": SEEDS[index], "accepted_clock_prefix": clock_records(SEEDS[index]), "releases": rows})
    return {"schema":"oph.mamenas_visser.gauge_label_transfer.v1", "seed": SEED,
            "sigma_native":"Q_p=0", "rails":RAILS, "shots_per_swap_bank":BOOKING_SHOTS,
            "shots_per_terminal_setting":TERMINAL_SHOTS,"comparisons":comparisons, "simultaneous_confidence_at_least":1-ALPHA,
            "exchange_control_probability_per_routing_seam":EXCHANGE,"labs":labs}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group=parser.add_mutually_exclusive_group()
    group.add_argument("--write", action="store_true")
    group.add_argument("--check", action="store_true")
    args=parser.parse_args()
    text=json.dumps(run(), indent=2, allow_nan=False)
    text=re.sub(r"\[\s*([\d.+eE-]+(?:,\s*[\d.+eE-]+)*)\s*\]",
                lambda m: "["+", ".join(s.strip() for s in m[1].split(","))+"]", text)+"\n"
    if args.write:
        RECEIPT.write_text(text)
    elif args.check:
        if text != RECEIPT.read_text():
            raise SystemExit("Gauge-boson detector receipt differs from replay")
        print("Gauge-boson detector receipt reproduced.")
    else:
        print(text, end="")


if __name__=="__main__":
    main()
