"""Simulate the register instruments and replay the uniform-source release."""
import argparse
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser.__main__ import overlap_records

from .coverage import APPOINTMENTS, PORTS, SEAMS, occupation_law, return_and_coverage


HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "records.json"
BOOKING_SHOTS, READ_SHOTS, WORD_SHOTS = 4_096, 8_192, 65_536
SEEDS = tuple(range(40704, 40708))
EDGES = tuple(edge for a, b in SEAMS for edge in ((a, b), (b, a)))
X = np.roll(np.eye(6), 3, axis=0)
PLUS = (np.eye(6) + X) / 2
KET = (np.eye(6)[0] + np.eye(6)[3]) / np.sqrt(2)
COHERENT = np.outer(KET, KET)
DEPHASED = np.diag(np.diag(COHERENT))
# At most nine panels per tape, three arms, two readers by twelve ports, plus one planted panel.
COMPARISONS = (len(SEEDS) * (len(APPOINTMENTS) + 2) * 3 + 1) * 2 * PORTS
HALF_WIDTH = np.sqrt(np.log(2 * COMPARISONS / .01) / (2 * READ_SHOTS))


def physical_probability(value):
    if not np.isfinite(value) or not -1e-10 <= value <= 1 + 1e-10:
        raise ArithmeticError(f"invalid probability {value}")
    return np.clip(value, 0, 1)


def reading(plus_counts, threshold):
    """A decoder on the terminal count records only. All complements are retained."""
    means = np.asarray(plus_counts) / READ_SHOTS
    return {"ports_above": np.flatnonzero(means - HALF_WIDTH > threshold).tolist(),
            "unresolved": np.flatnonzero(abs(means - threshold) <= HALF_WIDTH).tolist()}


def terminal_panel(states, rng):
    panel = {}
    probabilities = ([law.probability(rho, PLUS) for rho in states],
                     [(1 + law.probability(rho, rho)) / 2 for rho in states])
    for label, probs, threshold in zip(("intersector_plus", "swap_plus"), probabilities, (.75, .875), strict=True):
        counts = [int(rng.binomial(READ_SHOTS, physical_probability(p))) for p in probs]
        panel[label] = {"computed_plus": np.round(probs, 10).tolist(), "drawn_plus": counts,
                        "reading": reading(counts, threshold)}
    return panel


def sample_committed(operators, rho, rng):
    branches = [k @ rho @ k.conj().T for k in operators]
    chance_one = physical_probability(float(np.trace(branches[1]).real))
    tag = int(rng.random() < chance_one)
    weight = np.trace(branches[tag]).real
    if weight < 1e-12:
        raise ArithmeticError("attempted conditioning on an empty sector branch")
    return tag, branches[tag] / weight


def literal_history(seed):
    schedule_rng, bank_rng, detector_rng, branch_rng = [
        np.random.default_rng(seq) for seq in np.random.SeedSequence(seed).spawn(4)
    ]
    native = [COHERENT] * PORTS
    incoherent = [DEPHASED] * PORTS
    unitary = native.copy()
    committed = native.copy()
    # At fixed public bookings a port's two conditional trajectories suffice for
    # all 4,096 full words, including the singletons absent on an individual draw.
    branches = [None] * PORTS
    first_probabilities = [None] * PORTS
    visited, census = set(), [None] * PORTS
    capture_times = set(APPOINTMENTS)
    first_one = cover = None
    tape, panels = [], []
    for n in range(APPOINTMENTS[-1] + 1):
        if n in capture_times:
            panels.append({"completed_bookings": n,
                           "native": terminal_panel(native, detector_rng),
                           "dephased_source": terminal_panel(incoherent, detector_rng),
                           "unitary_control": terminal_panel(unitary, detector_rng)})
        if n == APPOINTMENTS[-1]:
            break
        i = int(schedule_rng.integers(len(EDGES)))
        edge = EDGES[i]
        a, b = edge
        contrast = overlap_records(native[a], native[b], bank_rng, BOOKING_SHOTS)
        counts = contrast["swap_records"]
        operators = law.seam_kraus(edge, np.sqrt(contrast["phi_estimate"]))
        # With K_j = W P_j the projectors sum to I, hence sum(K_j) = W.
        w = sum(operators)
        sector_reads = []
        for port in edge:
            native[port] = law.channel(operators, native[port])
            incoherent[port] = law.channel(operators, incoherent[port])
            unitary[port] = w @ unitary[port] @ w.conj().T
            tag = None
            if census[port] is None:
                raw = [k @ committed[port] @ k.conj().T for k in operators]
                weights = [float(np.trace(block).real) for block in raw]
                first_probabilities[port] = np.round(weights, 12).tolist()
                branches[port] = [block / weight for block, weight in zip(raw, weights, strict=True)]
                tag, committed[port] = sample_committed(operators, committed[port], branch_rng)
                census[port] = tag
            else:
                # The first report at this port is the last before the terminal read.
                committed[port] = law.channel(operators, committed[port])
                branches[port] = [law.channel(operators, state) for state in branches[port]]
            sector_reads.append(tag)
        tape.append([i, *[counts[k]["yes"] for k in ("aa", "bb", "ab")], *sector_reads])
        visited.update(edge)
        if len(visited) == PORTS - 1 and first_one is None:
            first_one = n + 1
            capture_times.add(first_one)
        if len(visited) == PORTS and cover is None:
            cover = n + 1
            capture_times.add(cover)
    # Fresh sector measurement by a second observer on the same committed copy.
    terminal = [int(branch_rng.random() < physical_probability(law.probability(rho, law.SECTORS[1])))
                for rho in committed]
    tested_branches = [None if pair is None else np.round(
        [law.probability(rho, law.SECTORS[1]) for rho in pair], 12).tolist() for pair in branches]
    return {"seed": seed, "first_booking_with_one_untouched": first_one,
            "first_booked_full_coverage": cover, "booking_index_aa_bb_ab_tag_a_tag_b": tape,
            "first_sector_read_by_port": census, "fresh_terminal_sector_read": terminal,
            "first_visit_sector_probabilities": first_probabilities,
            "terminal_one_probability_given_each_first_tag": tested_branches,
            "terminal_panels": panels}


def committed_release(coverage):
    """Enumerate all committed words. Sample from the exact law on fully covered starts."""
    rng = np.random.default_rng(40708)
    masks = np.arange(1 << PORTS)
    word_counts = rng.multinomial(WORD_SHOTS, np.full(len(masks), 1 / len(masks)))
    weights = np.array([int(mask).bit_count() for mask in masks])
    histogram = np.bincount(weights, weights=word_counts, minlength=PORTS + 1).astype(int)
    panel = coverage["panels"][-1]
    total = int(panel["unordered_seam_sequences"])
    covered = int(panel["sequences_by_untouched_count_0_to_12"][0])
    acquired = Fraction(covered, total) * Fraction(PORTS, 1 << PORTS)
    return {
        "draw_seed": 40708, "fully_covered_draws": WORD_SHOTS,
        "drawn_counts_in_bitmask_order": word_counts.tolist(),
        "drawn_counts_by_occupation_0_to_12": histogram.tolist(),
        "drawn_singletons_by_original_and_native_terminal_port": word_counts[1 << np.arange(PORTS)].tolist(),
        "computed_occupation_given_coverage_by_independent_sector_one_probability": {
            str(p): [str(x) for x in occupation_law(p)] for p in (Fraction(1, 4), Fraction(1, 2), Fraction(3, 4))
        },
        "common_fair_bit_control_occupation_counts_out_of_two": [1] + [0] * (PORTS - 1) + [1],
        "unconditional_chance_of_covered_singleton_by_cap": str(acquired),
        "unconditional_chance_of_timeout_by_cap": str(1 - Fraction(covered, total)),
    }


def check_measurements(report):
    """Fail on a changed physical law, a lost count bank or a decoder unable to resolve it."""
    for reader in ("intersector_plus", "swap_plus"):
        if report["planted_coherent_port_7"][reader]["reading"] != {"ports_above": [7], "unresolved": []}:
            raise ValueError("planted single-port sensitivity check failed")
    for tape in report["literal_histories"]:
        edges = [EDGES[row[0]] for row in tape["booking_index_aa_bb_ab_tag_a_tag_b"]]
        for port, first in enumerate(tape["first_sector_read_by_port"]):
            if first is not None and tape["fresh_terminal_sector_read"][port] != first:
                raise ValueError("the second sector reader disagrees with the acquired word")
            if first is not None and (tape["first_visit_sector_probabilities"][port] != [.5, .5] or
                                      tape["terminal_one_probability_given_each_first_tag"][port] != [0., 1.]):
                raise ValueError("the literal sector branches violate the uniform-word reduction")
        for panel in tape["terminal_panels"]:
            seen = set().union(*edges[:panel["completed_bookings"]])
            untouched = sorted(set(range(PORTS)) - seen)
            for arm, reader, expected in (
                ("native", "intersector_plus", untouched), ("native", "swap_plus", untouched),
                ("dephased_source", "intersector_plus", []), ("dephased_source", "swap_plus", []),
                ("unitary_control", "swap_plus", list(range(PORTS))),
            ):
                bank = panel[arm][reader]
                prediction = np.full(PORTS, .5 if reader == "intersector_plus" else .75)
                prediction[expected] = 1
                if not np.allclose(bank["computed_plus"], prediction, atol=1e-9, rtol=0):
                    raise ValueError("the executed channel disagrees with the predicted detector law")
                if bank["reading"] != {"ports_above": expected, "unresolved": []}:
                    raise ValueError("the drawn count banks failed the preassigned resolution gate")
    return report


def run():
    coverage = return_and_coverage()
    planted = [DEPHASED] * PORTS
    planted[7] = COHERENT
    report = {"schema": "oph.mamenas_visser.ow04.uniform_release.v1",
              "candidate_sha256": sha256(Path(law.__file__).read_bytes()).hexdigest(),
              "design_sha256": sha256((HERE / "DESIGN.md").read_bytes()).hexdigest(),
              "experiment_sha256": {file: sha256((HERE / file).read_bytes()).hexdigest()
                                    for file in ("__main__.py", "coverage.py")},
              "ordered_seams": EDGES, "booking_trials_per_bank": BOOKING_SHOTS,
              "read_trials_per_port_and_reader": READ_SHOTS, "simultaneous_comparison_bound": COMPARISONS,
              "hoeffding_probability_half_width": float(HALF_WIDTH),
              "coverage_and_return": coverage, "committed_acquisition": committed_release(coverage),
              "literal_histories": [literal_history(seed) for seed in SEEDS],
              "planted_coherent_port_7": terminal_panel(planted, np.random.default_rng(40709))}
    return check_measurements(report)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--record", action="store_true", help="create the first receipt")
    mode.add_argument("--check", action="store_true", help="replay without changing the receipt")
    args = parser.parse_args()
    text = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    if args.record:
        with RECEIPT.open("x") as output:
            output.write(text)
    elif text != RECEIPT.read_text():
        raise SystemExit("uniform-release replay differs from records.json")
    else:
        print("The complete uniform-source stability receipt matches.")


if __name__ == "__main__":
    main()
