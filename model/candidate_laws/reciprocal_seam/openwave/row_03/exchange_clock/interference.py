"""Compare Level 202 position records before and after erasing exchange phase."""

import argparse
from itertools import product
import json
from math import asin, log, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import eigh, expm

from model.executable_model.carrier import CELL_SEAMS
from model.experiments.joined_seam.replay import KAPPA
from ...row_02.reservoir_phase import LABELS, path_embedding, source
from ..local_clock_fringe.attachments import chamber_energy
from ..local_clock_fringe.carried_hand import A, B, PARTNER, PAULI, TICK, auth, gate, plan, station_bank
from ..release_clock import large_cuts
from .measure import evolve, generator
from .slice_readout import PULSES as APERTURE_PULSES, native_geometry

OUT = Path(__file__).with_name("interference-readout.json")
SHOTS = 1 << 18
SIGN_RADIUS = sqrt(log(2 * 192 / .01) / (2 * SHOTS))
JOINT_OUTCOMES = tuple(product((A, B), (-1, 1), (-1, 1)))
PULSES = (0, 1, 2, 3, 6, 9, 12)
IDENTITY = np.eye(2)
SWAP = IDENTITY[::-1]
ODD = (IDENTITY - SWAP) / 2
EVEN = (IDENTITY + SWAP) / 2
H = KAPPA * IDENTITY + ODD


def position_and_tag(rng, rho, heralds):
    position = np.diag(rho).real
    assert abs(sum(position) - 1) < 2e-14
    outcomes = []
    for axis, substates in zip(PAULI, heralds, strict=True):
        weak = {(a, b): np.trace((IDENTITY + a * axis) / 2 @ substates[LABELS.index(b)]).real
                for a in (-1, 1) for b in (-1, 1)}
        p = np.array([position[int(owner == B)] * weak[a, b] for owner, a, b in JOINT_OUTCOMES])
        np.testing.assert_allclose(p.sum(), 1., atol=2e-14, rtol=0)
        p = p.clip(0, 1)
        counts = rng.multinomial(SHOTS, p / p.sum())
        assert all(n == 0 for (_, a, b), n in zip(JOINT_OUTCOMES, counts, strict=True) if a == b)
        near = counts[:4].sum() / SHOTS
        assert abs(near - position[0]) < SIGN_RADIUS
        outcomes.append(counts.tolist())
    return outcomes


def vacancy_seam(raw, formation_geometry, rng):
    booking, heralds = source()
    assert booking == (A, B, PARTNER)
    path_embedding()
    rails, _ = plan(raw)
    # The two detectors are contact mouths on the authenticated later
    # weak/vacancy booking. The original weak partner remains a spectator.
    mouths = [rail[0] for rail in rails]
    assert tuple(formation_geometry["owners"]) == (A, PARTNER)
    birth_port = formation_geometry["gateway_ports_in_each_owner"][0]
    exit_port = mouths[0][1]
    interior = 0
    local_route = [birth_port, interior, exit_port]
    seams = {tuple(sorted(edge)) for edge in CELL_SEAMS}
    assert all(tuple(sorted(edge)) in seams for edge in zip(local_route, local_route[1:]))
    # Route the original occupied component onto the later gateway. The
    # two spare ports are vacant in this isolated fixture, and the
    # untouched partner heralds the same weak code after every swap.
    handoff = gate(3, 1, 2, pi) @ gate(3, 0, 1, pi) @ np.eye(3)[:, 0]
    np.testing.assert_allclose(handoff, [0., 0., 1.], atol=2e-14, rtol=0)
    init = np.diag([1., 0.])
    full_swap = expm(-1j * pi * H)
    np.testing.assert_allclose(full_swap, SWAP, atol=2e-14, rtol=0)
    continued = expm(-.5j * pi * H)
    split = continued @ init @ continued.conj().T
    swapped = full_swap @ split @ full_swap.conj().T
    mixed = (split + swapped) / 2
    np.testing.assert_allclose(mixed, EVEN @ split @ EVEN + ODD @ split @ ODD,
                               atol=2e-14, rtol=0)
    for prepared in (init, split, swapped, mixed):
        np.testing.assert_allclose([np.trace(p @ prepared).real for p in (EVEN, ODD)],
                                   [.5, .5], atol=2e-14, rtol=0)
    for prepared in (split, swapped, mixed):
        np.testing.assert_allclose(np.diag(prepared), [.5, .5], atol=2e-14, rtol=0)

    clocks = station_bank(rng, {str(p): p for p in PULSES})["decoded_records"]
    records = []
    for pulses in PULSES:
        t = pulses * TICK
        u = expm(-1j * t * H)
        row = {"same_appointment_at_both_observers": clocks[str(pulses)]}
        arms = (("continuous_after_local_delivery", init, (1 + np.cos(t)) / 2),
                ("midpoint_parked_slot", split, (1 - np.sin(t)) / 2),
                ("midpoint_full_swap_slot", swapped, (1 + np.sin(t)) / 2))
        for name, prepared, expected in arms:
            state = u @ prepared @ u.conj().T
            np.testing.assert_allclose(state[0, 0], expected, atol=2e-14, rtol=0)
            row[name] = position_and_tag(rng, state, heralds)
        after_erasure = u @ mixed @ u.conj().T
        np.testing.assert_allclose(after_erasure, IDENTITY / 2, atol=2e-14, rtol=0)
        # Same detectors, exactly equal replicate banks per coin label. No
        # position or sign outcome is discarded when the coin is withheld.
        pooled = np.array(row["midpoint_parked_slot"]) + np.array(row["midpoint_full_swap_slot"])
        assert np.all(abs(pooled[:, :4].sum(axis=1) / (2 * SHOTS) - .5) < SIGN_RADIUS)
        row["both_midpoint_slots_pooled"] = pooled.tolist()
        records.append(row)

    # Infer phase from signed location data on separate replicate banks.
    # Use the independently decoded station exposures, including the launch
    # offset, rather than the programmed durations used to generate outcomes.
    estimates = []
    observed_times = []
    for row in records:
        home = lambda arm: sum(row[arm][2][:4]) / SHOTS
        cosine = 2 * home("continuous_after_local_delivery") - 1
        sine = home("midpoint_full_swap_slot") - home("midpoint_parked_slot")
        estimates.append(cosine + 1j * sine)
        stamp = row["same_appointment_at_both_observers"]
        assert stamp[0]["read_elapsed_pulses"] == stamp[1]["read_elapsed_pulses"]
        observed_times.append(stamp[0]["read_elapsed_pulses"] * TICK)
    phases = np.unwrap(np.angle(estimates))
    phases -= phases[0]
    angle_bound = asin(sqrt(2) * 2 * SIGN_RADIUS)
    np.testing.assert_allclose(phases, observed_times, atol=2 * angle_bound, rtol=0)
    stop = PULSES.index(3)
    rate = phases[stop] / observed_times[stop]
    rate_radius = 2 * angle_bound / observed_times[stop]

    energy = chamber_energy(rng, SIGN_RADIUS)
    gap = energy["odd"]["observed_energy_relative_to_evacuated_rail"] - \
        energy["even"]["observed_energy_relative_to_evacuated_rail"]
    assert gap == 1
    return {"booking_with_original_partner": booking, "gateway_mouths": mouths,
            "deterministic_delivery_along_source_local_ports": local_route,
            "aperture": "Only the weak/vacancy gateway is active. The original partner is untouched.",
            "control": "After a quarter turn book one pi slot. Park the contact or execute its full swap.",
            "shots_per_weak_setting_per_arm": SHOTS, "joint_outcome_order_owner_active_sign_partner_sign": JOINT_OUTCOMES,
            "sector_energy_counts": energy, "measured_energy_gap": gap,
            "oscillation_rate_from_observer_phase_and_clock_counts": rate,
            "oscillation_rate_99pct_interval_given_booked_clock_menu": [rate - rate_radius, rate + rate_radius],
            "phases_inferred_from_terminal_position_counts": phases.tolist(),
            "probability_error_bound": SIGN_RADIUS, "records": records}


def two_cell_interference(geometry, rng):
    a, b = geometry["gateway_ports_in_each_owner"]
    mouth_pair = (a, 12 + b)
    assert tuple(geometry["owners"]) == large_cuts()[0]
    edges = {tuple(sorted((a + offset, b + offset))) for a, b in CELL_SEAMS for offset in (0, 12)}
    edges.add(mouth_pair)
    words, _, twice_h = generator(24, sorted(edges))
    near = np.array([tuple(sorted(w)) in edges for w in words])
    initial = np.zeros(len(words))
    initial[[words.index(mouth_pair), words.index(mouth_pair[::-1])]] = [1 / sqrt(2), -1 / sqrt(2)]
    values, basis = eigh(twice_h / 2)
    blocks = np.split(np.arange(len(values)), np.flatnonzero(np.diff(values) > 1e-9) + 1)
    groups = []
    for block in blocks:
        vectors = basis[:, block]
        component = vectors @ (vectors.T @ initial)
        weight = np.vdot(component, component).real
        if weight > 1e-22:
            groups.append((values[block].mean(), component, weight))
    energies = np.array([g[0] for g in groups])
    components = np.array([g[1] for g in groups])
    weights = np.array([g[2] for g in groups])
    np.testing.assert_allclose(components.sum(axis=0), initial, atol=2e-11, rtol=0)
    np.testing.assert_allclose(weights.sum(), 1., atol=1e-13, rtol=0)
    np.testing.assert_allclose(components @ (twice_h / 2), energies[:, None] * components,
                               atol=5e-12, rtol=0)
    local = components[:, near]
    contraction = local @ local.T
    stationary = float(np.trace(contraction))
    delays = np.array(APERTURE_PULSES) * TICK
    direct = evolve(twice_h, initial, delays)
    observed = np.sum(abs(direct[:, near])**2, axis=1)
    cross = np.cos(np.outer(delays, (energies[:, None] - energies).ravel())) @ contraction.ravel()
    np.testing.assert_allclose(cross, observed, atol=2e-11, rtol=0)
    # Independently propagate the energy-labelled branches through the
    # very same detector. Keep their probabilities before summing the labels.
    evolved = np.exp(-1j * np.outer(delays, energies))[:, :, None] * components[None, :, :]
    labelled_per_port = np.sum(abs(evolved)**2, axis=1)
    labelled = np.sum(labelled_per_port[:, near], axis=1)
    np.testing.assert_allclose(labelled, stationary, atol=2e-13, rtol=0)
    # Discarding the index on a uniform finite phase cycle implements the
    # same control on every location bin; no eigenphase is fitted to the clicks.
    sector = np.arange(len(energies))
    phase_cycle = np.exp(2j * pi * np.outer(sector, sector) / len(sector))
    scrambled = np.mean(abs(phase_cycle @ evolved)**2, axis=1)
    np.testing.assert_allclose(scrambled, labelled_per_port, rtol=0, atol=2e-13)
    assert np.ptp(observed) > .2
    records = []
    for p, pure, labelled in zip(APERTURE_PULSES, observed, labelled, strict=True):
        counts = rng.binomial(SHOTS, np.clip([pure, labelled], 0, 1))
        np.testing.assert_allclose(counts / SHOTS, [pure, labelled], atol=SIGN_RADIUS, rtol=0)
        records.append({"booked_aperture_pulses": p,
                        "linked_counts_with_coherent_then_labelled_energy_sectors": counts.tolist(),
                        "exact_coherent_probability": round(float(pure), 12),
                        "exact_energy_label_probability": round(float(labelled), 12)})
    return {"scope": "Energy-sector recording is a supplied comparison on the same two-cell aperture. "
                     "It preserves every energy-sector population and keeps coherence within equal energies.",
            "location_survey_trials_per_control": SHOTS, "resolved_populated_energy_sectors": len(groups),
            "energy_and_weight": [[round(float(e), 12), round(float(w), 12)] for e, w in zip(energies, weights)],
            "records": records}


def run(geometry):
    rng = np.random.default_rng(2026120381)
    return {"native_source_receipts": geometry,
            "isolated_vacant_gateway": vacancy_seam(geometry["vacant_gateway"], geometry["original_birth"], rng),
            "two_cells_with_original_birth_seam": two_cell_interference(geometry["original_birth"], rng)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--material", type=Path)
    parser.add_argument("--ports", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert bool(args.material) == bool(args.ports)
    assert args.material or not args.write
    if args.material:
        geometry = {"vacant_gateway": auth(args.material, args.ports),
                    "original_birth": native_geometry(args.material, args.ports)}
    else:
        geometry = json.loads(OUT.read_text())["native_source_receipts"]
    recorded = json.dumps(run(geometry), indent=2, allow_nan=False) + "\n"
    if args.write:
        OUT.write_text(recorded)
    else:
        assert OUT.read_text() == recorded, "Deposited interference reads differ"
    print("Level 202 position interference and phase-erasure controls verified.")
