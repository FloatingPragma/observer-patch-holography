"""Read the energy contrast during delivery and audit its vacancy reference."""

import argparse
import json
from math import log, pi, sqrt

import numpy as np
from scipy.linalg import expm

from model.executable_model.carrier import CELL_SEAMS
from .charge_delivery import delivery_study
from .staged_echo import HERE
from .tag_phase import chamber, clock_words
from .vacancy_spectrum import spectrum_study


RECEIPT = HERE / "chamber-loading.json"
SEED, SHOTS = 2026120390, 1 << 24
PULSE = pi / 1024


def terminal_overlap(launch, route, before, after, duration):
    # An auxiliary neutral Ramsey pointer selects the side on which the
    # chamber runs. Both alternatives deliver the entire occupied orbital.
    left = route @ (expm(-1j * duration * before) @ launch)
    right = expm(-1j * duration * after) @ (route @ launch)
    return np.vdot(left, right)


def work_reader(delivery):
    route = np.zeros((12, 12))
    route[delivery["full_chamber_port_map"], np.arange(12)] = 1
    birth = delivery["source"]["formation_mouths"][0]
    original = np.eye(12)[:, birth]
    received = route @ original
    full = chamber(CELL_SEAMS)
    matching = chamber(delivery["active_matching"])
    parked = np.zeros_like(full)
    identity = np.eye(12)
    # Every occupied component has the same external electric dressing at
    # the end of the transfer. The zero-field-work panel is the comparison.
    balanced = [r for r in delivery["field_balance"] if r["circulation_thirds"] == "-3/2"]
    assert len(balanced) == 2 and all(r["field_change"] == "0" for r in balanced)
    cases = {
        "source_switch": (original, np.eye(12), full, parked),
        "receiver_switch": (received, np.eye(12), matching, parked),
        "delivery": (original, route, full, matching),
        "inverse": (received, route.T, matching, full),
        "matched_chambers": (original, route, full, full),
        "calibrated_extra_bank_shift": (original, route, full, matching + 4 * identity),
    }
    rng = np.random.default_rng(SEED)
    bound = sqrt(2 * log(4 * len(cases) / .01) / SHOTS)
    clock = clock_words()
    dt = (clock[1][1] - clock[0][1]) * PULSE
    panels = {}
    for name, (point, word, on_source, on_bank) in cases.items():
        z = terminal_overlap(point, word, on_source, on_bank, dt)
        for offset in (1, 8):
            shifted = terminal_overlap(point, word, on_source + offset * identity,
                                       on_bank + offset * identity, dt)
            assert abs(shifted - z) < 1e-12
        counts = rng.binomial(SHOTS, np.clip([(1 + z.real) / 2, (1 + z.imag) / 2], 0., 1.))
        estimate = (2 * counts[1] / SHOTS - 1) / dt
        # Real symmetric source and bank generators make Im(z) odd in t.
        # The norm product rule bounds |z'''| by (||Hs||+||Hb||)^3.
        width = np.linalg.norm(on_source, 2) + np.linalg.norm(on_bank, 2)
        finite_step_error = width ** 3 * dt ** 2 / 6
        reference = point @ (on_source - word.T @ on_bank @ word) @ point
        assert abs(estimate - reference) <= bound / dt + finite_step_error
        panels[name] = {"positive_counts_XY": counts.tolist(), "inferred_mean_difference": estimate,
                        "simultaneous_99pc_halfwidth_including_step_error": bound / dt + finite_step_error,
                        "finite_step_error_bound": finite_step_error,
                        "exact_mean_difference_of_contact_operators": reference}
    return {"seed": SEED, "trials_per_quadrature_given_tag": SHOTS,
            "pointer": "Commissioned coherent switch read in X/Y on matched copies. "
                       "The signed Y slope measures the difference of mean contact energies. "
                       "It supplies a work contrast in exchange units.",
            "disjoint_clock_start_end": [clock[0][0], clock[1][0]], "guide_exposure_per_clock_read": "pi/1024",
            "panels": panels}


def study(archive):
    spectrum = spectrum_study(archive)
    delivery = delivery_study(archive)
    assert delivery["source"] == spectrum["preparations"]["source"]
    work = work_reader(delivery)
    means = work["panels"]
    readings = [means[n]["exact_mean_difference_of_contact_operators"]
                for n in ("source_switch", "receiver_switch", "delivery")]
    assert readings == [42.5, 8.5, 34.]
    alternative_assignments = []
    for offset in (0, 1, 8):
        source_open, source_parked = 42.5 + offset, offset
        bank_open, bank_parked = 8.5 + offset, offset
        assert [source_open - source_parked, bank_open - bank_parked, source_open - bank_open] == readings
        alternative_assignments.append({"offset_per_occupied_stock": offset, "vacancy": 0,
                                        "source_open_above_vacancy": source_open,
                                        "source_parked_above_vacancy": source_parked,
                                        "bank_open_above_vacancy": bank_open, "bank_parked_above_vacancy": bank_parked,
                                        "observable_switches_and_delivery": readings})
    return {"untreated_birth_and_vacancy_spectrum": spectrum, "balanced_delivery": delivery,
            "work_pointer": work, "consistent_total_energy_assignments": alternative_assignments}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", help="Optionally reauthenticate the native Level 202 ports and loads on disk")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    # Round only serialized float scalars to make roundoff from BLAS portable.
    def recorded(value):
        if isinstance(value, dict):
            return {k: recorded(v) for k, v in value.items()}
        if isinstance(value, (tuple, list)):
            return [recorded(v) for v in value]
        return round(float(value), 9) if isinstance(value, (float, np.floating)) else value

    result = recorded(study(args.archive))
    if args.verify:
        if json.loads(RECEIPT.read_bytes()) != result:
            raise ValueError("Chamber spectrum, receiver, work or reference audit changed")
        print("Verified vacancy spectrum, balanced native charge transfer and three independent work readings.")
    else:
        print(json.dumps(result, indent=2))
