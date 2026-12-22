"""Acquire and decode signed source, local clock and spatial response records."""
import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from ..clock_readout import angle_read, run_cli, signed, signed_error
from ..row_02.acquisition import histogram
from ..row_29.__main__ import TRIPLES
from .experiment import (
    COMPARISONS, HANDS, NAMES, SEEDS, SHOTS, SOURCES, clock,
    clocks_and_shells, federation_routes, imposed_phase, long_polarized, observe, path_read, repeated, service,
)


def draw(rng, probabilities):
    return {name: histogram(rng, p, SHOTS) for name, p in zip(HANDS, probabilities, strict=True)}


def minus(left, right):
    return [left[0] - right[1], left[1] - right[0]]


def scaled(interval, factor):
    return sorted(factor * x for x in interval)


def ratio(numer, denom):
    if denom[0] <= 0:
        raise ArithmeticError("clock calibration does not resolve the positive local turn")
    values = [a / b for a in numer for b in denom]
    return [min(values), max(values)]


def decode(opposite, like, calibration):
    eps = signed_error(SHOTS, COMPARISONS)
    dy = signed(opposite["Y"]) - signed(like["Y"])
    cal = signed(calibration["full"]["Y"]) - signed(calibration["idle"]["Y"])
    return {"phase_difference_rad": minus(angle_read(opposite, COMPARISONS), angle_read(like, COMPARISONS)),
            "normalized_y_difference": ratio([dy - 2*eps, dy + 2*eps], [cal - 2*eps, cal + 2*eps])}


def held(ranges, radii):
    w = (1/radii[2] - 1/radii[1]) / (1/radii[0] - 1/radii[1])
    one, two = scaled(ranges[0], w), scaled(ranges[1], 1 - w)
    prediction = [one[0] + two[0], one[1] + two[1]]
    residual = minus(ranges[2], prediction)
    covered = bool(residual[0] <= 0 <= residual[1])
    difference = minus(ranges[0], ranges[1])
    nonzero = not (difference[0] <= 0 <= difference[1])
    return {"predicted_phase": prediction, "held_minus_predicted": residual,
            "covered": covered, "nonzero_amplitude_resolved": nonzero,
            "nonzero_held_match": covered and nonzero}


def audit_banks(rng, conditionals):
    banks = {}
    for name, record in conditionals.items():
        triples = {key: histogram(rng, values, SHOTS)
                   for key, values in record["conditional_swap_triples"].items()}
        joint = np.asarray(list(record["joint_terminal_words"].values()))
        banks[name] = {"conditional_swap_counts": triples, "words": list(record["joint_terminal_words"]),
                       "word_by_outcome": {name: histogram(rng, joint[:, i, :], SHOTS)
                                           for i, name in enumerate(HANDS)}}
    return banks


def driver_check(rng, radii):
    results = {}
    for t in range(2):
        for metric in ("hops", "chord_in_edge_units"):
            distances = [v[metric] for v in radii.values()]
            shells = []
            for r in distances:
                banks = [draw(rng, imposed_phase(t, q, r)) for q in range(3)]
                interval = minus(angle_read(banks[1-t], COMPARISONS), angle_read(banks[t], COMPARISONS))
                shells.append({"radius": r, "banks": banks, "phase_difference_rad": interval})
            hold = held([x["phase_difference_rad"] for x in shells], distances)
            results[f"{metric}/sector_{t}"] = {"shells": shells, "fit": hold}
    return results


def acquire(seed, radii, laws, conditionals):
    rng = np.random.default_rng(seed)
    source_read = {str(q): histogram(rng, [law.probability(rho, eff) for eff in law.SECTORS], SHOTS)
                   for q, rho in enumerate(SOURCES)}
    calibrations = {}
    receipts = {}
    all_reads = {}
    repeat = {}
    for t in range(2):
        waiting, meters = clock((0, 1), t)
        cal = {key: draw(rng, observe(meters, law.channel(service((0, 1), bit), waiting)))
               for bit, key in enumerate(("idle", "full"))}
        calibrations[t] = cal
        for medium in NAMES:
            reads = []
            raw = []
            for hops in radii:
                banks = [draw(rng, laws[medium, t, q, hops]) for q in range(3)]
                raw.append(banks)
                reads.append(decode(banks[1-t], banks[t], cal))
            holds = {metric: held([x["phase_difference_rad"] for x in reads],
                                  [v[metric] for v in radii.values()])
                     for metric in ("hops", "chord_in_edge_units")}
            key = f"{medium}/sector_{t}"
            receipts[key] = raw
            all_reads[key] = {"shells": reads, "two_shell_fit": holds}
        for distant, edge in ((False, (0, 1)), (True, (8, 3))):
            for visits in (1, 3, 7):
                banks = [draw(rng, repeated(edge, t, q, distant, visits)) for q in range(3)]
                diff = minus(angle_read(banks[1-t], COMPARISONS), angle_read(banks[t], COMPARISONS))
                repeat[f"sector_{t}/{'far' if distant else 'near'}/visits_{visits}"] = {
                    "banks": banks, "phase_difference_rad": diff}
    larger = {}
    long_relay = {}
    for cells, path in federation_routes().items():
        edge = (path[-2] % 12, path[-1] % 12)
        for t in range(2):
            banks = [draw(rng, repeated(edge, t, q, True, 7)) for q in range(3)]
            larger[f"{cells}_cells/sector_{t}"] = {
                "banks": banks,
                "phase_difference_rad": minus(angle_read(banks[1-t], COMPARISONS),
                                              angle_read(banks[t], COMPARISONS))}
            factors, distributions = long_polarized(path, t)
            relay_banks = [draw(rng, p) for p in distributions]
            long_relay[f"{cells}_cells/sector_{t}"] = {
                "banks": relay_banks, "ordered_relay_factors": factors,
                "theoretical_difference_normalized_y": format(np.prod(factors)/6, ".8e"),
                "phase_difference_rad": minus(angle_read(relay_banks[1-t], COMPARISONS),
                                              angle_read(relay_banks[t], COMPARISONS))}
    return {"seed": seed, "source_sector_counts": source_read, "turn_calibrations": calibrations,
            "shell_source_banks": receipts, "shell_reads": all_reads, "repeated_clock": repeat,
            "federation_clock_at_seven_visits": larger, "representative_audit": audit_banks(rng, conditionals),
            "federation_aligned_frame_single_polarized_pass": long_relay,
            "externally_written_one_eighth_over_radius": driver_check(rng, radii)}


def run():
    """Replay both independent source-sector and clock-count banks."""
    radii, laws = clocks_and_shells()
    representative = (0, 1, 8, 3)
    conditionals = {name: path_read(representative, 1, 0, name, details=True) for name in NAMES}
    labs = [acquire(seed, radii, laws, conditionals) for seed in SEEDS]
    summary = {}
    for key, value in labs[0]["shell_reads"].items():
        summary[key] = {"shell_phase_midpoints": [float(np.mean(x["phase_difference_rad"])) for x in value["shells"]],
                        "shell_normalized_y_midpoints": [float(np.mean(x["normalized_y_difference"])) for x in value["shells"]],
                        "hops_held_residual": value["two_shell_fit"]["hops"]["held_minus_predicted"]}
    return {"schema": "mv.openwave.20.source-clock.v1", "law": law.NAME, "seeds": SEEDS, "shots_per_bank": SHOTS,
            "simultaneous_99_comparisons": COMPARISONS, "one_signed_mean_radius": signed_error(SHOTS, COMPARISONS),
            "source_index": ["first_triplet", "second_triplet", "balanced_blank"],
            "clock_outcomes": ["plus", "minus", "complement"], "shells": list(radii.values()),
            "representative_path": representative, "swap_triple_order": TRIPLES,
            "representative_conditionals": conditionals, "federation_routes": federation_routes(),
            "summary": summary, "labs": labs}


if __name__ == "__main__":
    run_cli(__file__, run)
