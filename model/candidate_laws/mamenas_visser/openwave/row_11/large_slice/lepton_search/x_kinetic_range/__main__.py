"""Calibrate and compare two kinetic readouts on the same qualified X stock."""

import argparse
import json
from math import pi, sqrt
from pathlib import Path

import numpy as np

from .....observer_atlas.smart_batch.records import counts, radius
from ..persistent_x_loop.__main__ import PORTS, archive_panels, graph_meters, visit_permutations
from ..x_dressed_translation.__main__ import LEVELS, compare, cut_preparation, electric_ledger, marked_words, step_reader
from ..x_passive_calorimetry.__main__ import clock_read, posted_clock


OUT = Path(__file__).with_name("receipt.json")
SEEDS = (271817, 271849)
STARTS = 2**28
CLOCK_OFFERS = 2**24
APERTURE = 1 / 64
SETTINGS = {"standing": 0, "quarter": pi / 2, "half": pi, "held_first": pi / 6, "held_alias": 5 * pi / 6}
TOL = 2e-11


def laplacian(step):
    adjacency = (step + step.conj().T).real
    return np.diag(adjacency.sum(axis=1)) - adjacency


def phase_read(rng, packet, step):
    """Keep both interference outputs, the shift refusal and the route refusal."""
    laws = [compare(packet, step, phase) for phase in (1, -1j)]
    records = [counts(rng, np.r_[APERTURE * law, 1 - APERTURE], STARTS) for law in laws]
    kept = [int(bank[:3].sum()) for bank in records]
    dials = [(int(bank[0]) - int(bank[1])) / n for bank, n in zip(records, kept, strict=True)]
    error = [radius(n, width=2) for n in kept]
    exact = np.vdot(packet, step @ packet)
    assert all(abs(measured - target) <= bound
               for measured, target, bound in zip(dials, (exact.real, exact.imag), error, strict=True))
    return {"bins": [bank.tolist() for bank in records], "quadratures": dials, "radii": error}


def clock_shelf(rng, energies):
    """Calibrate both quadratures of each supplied shelf frequency."""
    probabilities = (1 + np.stack((np.cos(energies), np.sin(energies)), axis=1)) / 2
    clicked = rng.binomial(CLOCK_OFFERS, probabilities.clip(0, 1))
    dials = 2 * clicked / CLOCK_OFFERS - 1
    measured = np.arctan2(dials[:, 1], dials[:, 0])
    angle_error = np.arcsin(2 * sqrt(2) * radius(CLOCK_OFFERS) / np.linalg.norm(dials, axis=1))
    assert np.all(abs(measured - energies) <= angle_error)
    return {"plus_bins": clicked.tolist(), "gaps": measured - measured[0], "error": angle_error + angle_error[0]}


def shelf_law(guide, packet, standing, basis):
    """Compare an explicit matched swap with its independently resolved spectra."""
    size = len(packet)
    swap = np.arange(size**2).reshape(size, size).T.ravel()
    total = np.kron(guide, np.eye(size)) + np.kron(np.eye(size), guide)
    np.testing.assert_allclose(total[np.ix_(swap, swap)], total, atol=TOL, rtol=0)
    delivered = np.outer(packet, standing).ravel()[swap].reshape(size, size)
    joint = abs(basis.conj().T @ delivered @ basis.conj())**2
    np.testing.assert_allclose(joint[1:], 0, atol=TOL, rtol=0)
    return joint


def work_read(rng, law, shelf, exact_mean):
    bank = counts(rng, np.r_[APERTURE * law.ravel(), 1 - APERTURE], STARTS)
    recorded = bank[:-1].reshape(law.shape)
    assert recorded[1:].sum() == 0
    retained = int(recorded.sum())
    rates = recorded.sum(axis=0) / retained
    mean = float(rates @ shelf["gaps"])
    width = float(max(shelf["gaps"] + shelf["error"]) - min(shelf["gaps"] - shelf["error"]))
    error = radius(retained, width=width) + float(rates @ shelf["error"])
    assert abs(mean - exact_mean) <= error
    return {"receiver_bins_with_donor_at_standing_line": recorded[0].tolist(),
            "route_refused": int(bank[-1]), "work": mean, "radius": error}


def forecast(work, phase, standing):
    quarter, half = work["quarter"], work["half"]
    nearest, nearest_error = half["work"] / 2, half["radius"] / 2
    second = (quarter["work"] - nearest) / 2
    second_error = (quarter["radius"] + nearest_error) / 2
    visibility = standing["quadratures"][0]
    assert visibility > standing["radii"][0]
    x = float(np.clip(phase["quadratures"][0] / visibility, -1, 1))
    x_error = (phase["radii"][0] + standing["radii"][0]) / visibility
    first_term, second_term = 1 - x, 2 * (1 - x**2)
    return {
        "work": nearest * first_term + second * second_term,
        "radius": nearest_error * first_term + second_error * second_term
        + (abs(nearest) + nearest_error + 4 * (abs(second) + second_error)) * x_error,
    }


def run_panel(day, orientation, incoming, visits, permutations, moves):
    prepared, returned_x = cut_preparation(incoming, visits, orientation, permutations)
    words = marked_words(prepared, permutations, moves)
    step = step_reader(words, orientation, permutations)
    first, second = laplacian(step), laplacian(step @ step)
    clock = posted_clock(visits)
    gap = clock[-1]
    guides = {"one_step": gap * 7 / 12 * first, "one_and_two_steps": gap * 7 / 32 * (first + second)}
    packets = {name: np.exp(-1j * phase * LEVELS) / sqrt(len(LEVELS)) for name, phase in SETTINGS.items()}
    np.testing.assert_allclose([abs(packet)**2 for packet in packets.values()],
                               1 / len(LEVELS), atol=TOL, rtol=0)
    sharp = [abs(packet @ words.reshape(len(words), -1))**2 for packet in packets.values()]
    np.testing.assert_allclose(sharp, np.broadcast_to(sharp[0], np.shape(sharp)), atol=TOL, rtol=0)
    full = np.linalg.matrix_power(step, 3)
    for reader in (full, full.conj().T):
        np.testing.assert_allclose(np.vdot(packets["held_first"], reader @ packets["held_first"]),
                                   np.vdot(packets["held_alias"], reader @ packets["held_alias"]), atol=TOL)
    plans = {}
    for name, guide in guides.items():
        energies, basis = np.linalg.eigh(guide)
        assert abs(energies[0]) < TOL and 0 < energies[1] <= energies[-1] < pi
        np.testing.assert_allclose(guide @ packets["standing"], 0, atol=TOL, rtol=0)
        laws = {arm: shelf_law(guide, packet, packets["standing"], basis) for arm, packet in packets.items()}
        exact = {arm: float(np.vdot(packet, guide @ packet).real) for arm, packet in packets.items()}
        np.testing.assert_allclose([laws[arm].sum(axis=0) @ energies for arm in SETTINGS],
                                   list(exact.values()), atol=TOL, rtol=0)
        np.testing.assert_allclose(exact["quarter"], gap, atol=TOL, rtol=0)
        plans[name] = energies, laws, exact
    labs = []
    for seed in SEEDS:
        rng = np.random.default_rng([seed, day])
        ruler = clock_read(rng, clock)
        phases = {arm: phase_read(rng, packet, step) for arm, packet in packets.items()}
        results = {}
        for name, (energies, laws, exact) in plans.items():
            shelf = clock_shelf(rng, energies)
            observed = {arm: work_read(rng, law, shelf, exact[arm]) for arm, law in laws.items()}
            ref = observed["quarter"]
            assert abs(ref["work"] - ruler["measured_gap"]) <= ref["radius"] + ruler["gap_radius"]
            predicted = {arm: forecast(observed, phases[arm], phases["standing"])
                         for arm in ("held_first", "held_alias")}
            for arm, prediction in predicted.items():
                assert abs(prediction["work"] - exact[arm]) <= prediction["radius"]
                assert abs(prediction["work"] - observed[arm]["work"]) <= prediction["radius"] + observed[arm]["radius"]
            results[name] = {"shelf": shelf, "direct": observed, "forecast": predicted}
        for arm in ("half", "held_first", "held_alias"):
            a, b = (result["direct"][arm] for result in results.values())
            assert abs(a["work"] - b["work"]) > a["radius"] + b["radius"]
        labs.append({"booked_mark_clock": ruler, "step": phases, "kinetic_comparisons": results})
    return {"sweep": day, "orientation": orientation, "archive_8_9_byte": f"{clock[0]:02x}",
            "original_X_clock_rung_law": abs(clock[2].conj().T @ returned_x)**2,
            "exact_work_per_guide_and_setting": {name: plan[-1] for name, plan in plans.items()},
            "comparison_banks": labs}


def plain(value):
    if isinstance(value, dict):
        return {key: plain(child) for key, child in value.items()}
    if isinstance(value, np.ndarray):
        return plain(value.tolist())
    if isinstance(value, (list, tuple)):
        return [plain(child) for child in value]
    if isinstance(value, float):
        return round(value, 11)
    return value


def run():
    panels, archive = archive_panels()
    permutations = visit_permutations()
    links, _, _ = graph_meters()
    moves = np.column_stack([np.eye(12, dtype=int)[end] - np.eye(12, dtype=int)[start]
                             for start, end in zip(PORTS, (*PORTS[1:], PORTS[0]), strict=True)])
    return plain({"archive": archive, "ports": PORTS, "fixed_all_plus_return_probability": APERTURE,
                  "settings_radians_per_dressed_step": SETTINGS, "start_count_each": STARTS,
                  "shelf_phase_count_each": CLOCK_OFFERS, "bank_seeds": SEEDS,
                  "sharp_electric_read": electric_ledger(links, moves),
                  "sweeps": [run_panel(*panel, permutations, moves) for panel in panels]})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    if args.write:
        OUT.write_text(json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n")
    elif json.loads(OUT.read_text()) != result:
        raise SystemExit("X kinetic reference comparison differs from the receipt")
    print("Verified the two independent reference forecasts and the two held X work contrasts.")
