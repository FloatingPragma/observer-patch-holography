"""Replay the one-anchor return, composition and sector-reflection comparisons."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.interval_echo.clock import material_replay
from model.candidate_laws.mamenas_visser import candidate as mv
from model.executable_model import federation
from model.experiments.interval_echo_clock.publication import SCHEDULE
from model.experiments.mamenas_visser.__main__ import overlap_records, rank_one
from model.experiments.mamenas_visser.clock_bridge import SEEDS

from .acquisition import SHOTS, address_records, analyzers, formation, histogram, mode_frame, projector
from .spectroscopy import APPOINTMENTS, BANK_LIMIT, GOLDEN_SQUARE, collect, ratio

HERE = Path(__file__).resolve().parent
SEED = 2026112902


def compact(value):
    if isinstance(value, dict):
        return {str(k): compact(v) for k, v in value.items()}
    if isinstance(value, (tuple, list)):
        return [compact(item) for item in value]
    if isinstance(value, (float, np.floating)):
        return float(f"{value:.13g}") if 0 < abs(value) < 1e-9 else round(float(value), 11) or 0.
    return value


def positive_controls(rng, contrast):
    edge = (0, 1)
    axial, circular = mode_frame(edge, 1, contrast)
    output = mv.channel(mv.seam_kraus(edge, contrast), projector(axial))
    return {h: histogram(rng, [mv.probability(output, e) for e in analyzers(axial, circular, h)])
            for h in ("X", "Y")}


def run():
    rng = np.random.default_rng(SEED)
    pure = rank_one(np.eye(3)[0], sector=1)
    standard = overlap_records(pure, mv.SECTORS[0]/3, rng, SHOTS, alpha=.005)
    shifted = overlap_records(pure, rank_one(np.eye(3)[0]), rng, SHOTS, alpha=.005)
    standard_s, shifted_s = np.sqrt([standard["phi_estimate"], shifted["phi_estimate"]])
    cover_rng = np.random.default_rng(np.random.SeedSequence([SEED, 1]))
    source = address_records(rng, standard_s, cover_rng)
    distances = np.array(source["two_source_placements_by_distance_1_2_3"])
    labs = []
    for seed in SEEDS:
        journey = material_replay(federation(0), SCHEDULE, seed=seed)
        bits = [event["tick"] for event in journey["local_events"]]
        if sum(bits) != journey["reunion"]["traveller"]:
            raise ArithmeticError("clock transcript disagrees with its reunion counter")
        panels = collect(rng, standard_s, shifted_s, bits, distances)
        comparisons = {name: ratio(panels[name], panels["excess"])
                       for name in ("separated", "one_stock_detuned", "vacancy")}
        comparisons["vacancy_with_doubled_second_triplet"] = ratio(panels["vacancy"], panels["twice_second_triplet"])
        comparisons["vacancy_with_equal_gap_control"] = ratio(panels["vacancy"], panels["matched_gap_control"])
        for name in ("vacancy", "vacancy_with_doubled_second_triplet", "vacancy_with_equal_gap_control"):
            low, high = comparisons[name]["interval_keV"]
            comparisons[name]["compatible_with_one_percent_conjugate_mass_band"] = bool(
                low <= 511*1.01 and high >= 511*.99)
        labs.append({"clock_seed": seed, "traveller_bits": bits, "reunion": journey["reunion"],
                     "phase_banks": panels, "comparisons": comparisons})
    receipt = {"schema": "oph.mamenas_visser.rest_energy.v1", "seed": SEED, "enrollments_per_bank": SHOTS,
               "candidate_sha256": hashlib.sha256(Path(mv.__file__).read_bytes()).hexdigest(),
               "clock_schedule": list(SCHEDULE), "phase_signed_means": 2*len(APPOINTMENTS)*(6*2 + 2*4),
               "simultaneous_hoeffding_bank_budget": BANK_LIMIT,
               "standard_swap_booking": standard, "detuned_swap_booking": shifted,
               "return": source, "labs": labs, "axial_source_control": positive_controls(rng, standard_s),
               "formation": formation(rng, (0, 1), standard_s),
               "sector_gap_ratios_large_over_small_all_nonzero_transitions":
                   [GOLDEN_SQUARE/2, GOLDEN_SQUARE, 2*GOLDEN_SQUARE]}
    return compact(receipt)


def checks(result):
    errors = []
    if result["phase_signed_means"] > result["simultaneous_hoeffding_bank_budget"]:
        errors.append("simultaneous interval exceeds its bank budget")
    returns = result["return"]
    if returns["two_port_effect_and_support_tolerance"] > 1e-10 or returns["native_full_word_repeat"] != 1:
        errors.append("source-return identity fails")
    for name, words in returns["source_tables"].items():
        if any(w["sector_word"] != w["repeat_word"] for w in words["words"]):
            errors.append(f"{name}: address lost")
    for lab in result["labs"]:
        results = lab["comparisons"]
        for name, expected in (("separated", 1022.), ("vacancy", 511*GOLDEN_SQUARE),
                               ("vacancy_with_doubled_second_triplet", 511*GOLDEN_SQUARE/2),
                               ("vacancy_with_equal_gap_control", 511.)):
            line = results[name]
            if abs(line["computed_energy_keV"] - expected) > 1e-7:
                errors.append(f"{name}: computed phase relation failed")
            if not line["interval_keV"][0] <= expected <= line["interval_keV"][1]:
                errors.append(f"{name}: independent detector draws missed their registered interval")
        if results["one_stock_detuned"]["interval_keV"][0] <= 1022:
            errors.append("two-source receiver did not resolve the detuned second stock")
        if results["vacancy"]["interval_keV"][0] <= 511*1.01:
            errors.append("reflected transition unresolved from the conjugate-mass band")
    formation_banks = result["formation"]
    for h in ("X", "Y"):
        original = formation_banks["registered_zero"][h]["probability"]
        shifted = formation_banks["registered_quarter_turn"][h]["probability"]
        if not np.array_equal(original, shifted):
            errors.append("quarter-turn gauge altered a registered sector/terminal outcome")
        if not np.allclose(original, [[.25, .25, 0], [.25, .25, 0]], rtol=0, atol=1e-10):
            errors.append("registered branch carries a host–defect fringe")
        if not np.allclose(result["axial_source_control"][h]["probability"], [.5, .5, 0], rtol=0, atol=1e-10):
            errors.append("axial source carries an oscillation")
    weak_y = np.sum(formation_banks["unsharp_quarter_turn"]["Y"]["probability"], axis=0)
    if abs((weak_y[0]-weak_y[1]) - np.sqrt(3)/2) > 1e-9:
        errors.append("unsharp receiver missed the relative phase control")
    return errors


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group(required=True)
    modes.add_argument("--check", action="store_true", help="compare against the saved exploratory replay")
    modes.add_argument("--record", type=Path, help="write a first receipt to a path that does not exist")
    args = parser.parse_args(argv)
    result = run()
    errors = checks(result)
    if errors:
        parser.exit(1, "\n".join(errors) + "\n")
    if args.check:
        if json.loads((HERE / "results.json").read_text()) != result:
            parser.exit(1, "OW-02 detector receipt differs from the saved run\n")
        print("OW-02: return, separated-copy phase, sector reflection and formation controls reproduced")
    else:
        with args.record.open("x", encoding="utf-8") as out:
            out.write(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
