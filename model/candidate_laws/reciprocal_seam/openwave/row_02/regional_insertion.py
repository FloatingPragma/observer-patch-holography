"""Regional entropy under a tagged insertion and a native source switch.

Historical replay of the registered December 1 preparation. Its material detector and archive identifiers belong to that acquisition.
"""
import argparse
from collections import Counter
from hashlib import sha256
import json
from math import log, log1p
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from scipy.stats import beta

from model.experiments.joined_seam.replay import DOUBLE, VACANT
from ...experiments.neutral_current.native_preparation import NativePreparation, build_table
from ...thermal_probes.work.work_probe import observed
from ..row_26.exterior_source_probe import transfers
from .herald import require, single_pair_laws

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[1]
RECORDS = HERE / "regional-insertion-records.npz"
RESULT = HERE / "regional-insertion.json"
MATCHED = HERE.parent / "row_26/exterior-source-observations.npz"
HEAT = LAW / "thermal_history/heat/contacts.json"
SOURCE_SEED = 2026120113
REFERENCE_START = 2026221000
N = 8192


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def isolated_births():
    """Pick the first eligible station by address before studying any reference outcomes."""
    with np.load(MATCHED, allow_pickle=False) as data:
        require(int(data["seed"]) == SOURCE_SEED, "Unexpected source cohort")
        graph, reverse, arms = data["neighbors"], data["reverse"], data["rows"][0]
        histories = data["histories"][0]
        selected = []
        for center, (blank, source) in enumerate(arms):
            require(np.array_equal(blank[:, 7:14], source[:, 7:14]), "Changed enrollment")
            off, on = (transfers(graph, reverse, arm) for arm in (blank, source))
            if not off <= on or len(on - off) != 1:
                continue
            donor, receiver = next(iter(on - off))
            if donor != center or tuple(blank[[donor, receiver], 1]) != (0, 0):
                continue
            require(tuple(source[[donor, receiver], 1]) == (1, 1), "Uncorroborated formation")
            require(np.array_equal(np.flatnonzero(blank[:, 0] != source[:, 0]), [center]),
                    "Preparation changed at another station")
            for arm, journal in zip((blank, source), histories[center], strict=True):
                require((journal != 65535).all() and
                        np.all(((journal >> 2) & 3) == arm[:, 0][None, :]),
                        "The completed observers disagree about an origin")
            selected.append((donor, receiver))
    require(bool(selected), "No isolated repair")
    return selected, len(arms)


def acquire(folder, table):
    selected, _ = isolated_births()
    donor, receiver = selected[0]
    native = NativePreparation(folder, table or build_table(folder), level=1, seed=SOURCE_SEED, release="20261201-coupled-v2")
    with np.load(MATCHED, allow_pickle=False) as data:
        require(np.array_equal(native.untreated, data["primary_rows"]), "Reference replay failed")
    slot = list(native.graph[donor]).index(receiver)
    backlink = int(native.reverse[donor, slot])
    pairs = np.empty((N, 2, 48), dtype=np.uint8)
    offered, treated = [], []
    for i in range(N):
        native.seed = REFERENCE_START + i
        rows = native.run({})
        history = observed(lambda k: (tuple(map(int, native.graph[k])), rows[k]))
        left, right = [history(k) for k in (donor, receiver)]
        pairs[i] = rows[[donor, receiver]]
        # Select by the blank's readings before consulting any active arm. Both
        # sites remain vacant, and the donor's first service is with this receiver.
        if left[:2] != (0, 0) or right[:2] != (0, 0) or not left[2] or left[2][0][1] != receiver:
            continue
        formed = native.run({donor: (2, -1, -1, -1)})
        before, after = (transfers(native.graph, native.reverse, arm) for arm in (rows, formed))
        require(after == before | {(donor, receiver)} and (donor, receiver) not in before and
                np.array_equal(rows[:, 7:14], formed[:, 7:14]), "Nonlocal alteration of the booking")
        require(np.array_equal(np.flatnonzero(rows[:, 0] != formed[:, 0]), [donor]) and
                np.array_equal(np.flatnonzero(rows[:, 1] != formed[:, 1]), sorted([donor, receiver])),
                "Altered another preparation or release")
        require(tuple(formed[[donor, receiver], 1]) == (1, 1), "Unexpected release")
        offered.append(i)
        treated.append(formed[[donor, receiver]])
    np.savez_compressed(RECORDS, rows=pairs, ports=[slot, backlink], owners=[donor, receiver],
                        eligible=np.array(offered), treated=np.array(treated),
                        first_seed=REFERENCE_START, kernel=native.kernel_hash)


def score(blank_count, inserted_count, independent_trials=False):
    """Entropy derivative for p_epsilon = p + epsilon*(delta_inserted - delta_blank)."""
    require(blank_count > 0 and inserted_count > 0, "Reference lacks a measured outcome")
    out = {"blank": blank_count, "inserted": inserted_count,
           "slope_nats_per_probability": log(blank_count / inserted_count)}
    if independent_trials:
        # Conditional binomial interval for the odds of the two outcomes on independent
        # pseudo-random releases. Shared owners across the spatial census forbid this use there.
        lo = beta.ppf(0.025, blank_count, inserted_count + 1)
        hi = beta.ppf(0.975, blank_count + 1, inserted_count)
        out["sampling_model_95pct_log_odds"] = [float(log(x / (1 - x))) for x in (lo, hi)]
    return out


def signed_aperture(vacant, held, born):
    """Release-meter expectation on fresh copies, resolved through the weak aperture."""
    # The free Z meter on a held five-level stock gives each weak sign with
    # probability 1/5. The registered strict birth gives each sign with probability 1/2.
    expected = held / 5 + born / 2
    return {"vacancies": vacant, "initially_held_singles": held, "strict_born_singles": born,
            "expected_lower_count": expected, "expected_upper_count": expected,
            "vacancy_to_lower_slope_nats": log(vacant / expected),
            "vacancy_to_upper_slope_nats": log(vacant / expected)}


def same_station():
    selected, tested = isolated_births()
    with np.load(RECORDS, allow_pickle=False) as data:
        rows = data["rows"]
        require(rows.shape == (N, 2, 48) and int(data["first_seed"]) == REFERENCE_START and
                tuple(data["owners"]) == selected[0], "Unmatched unforced reference cohort")
        ports = data["ports"]
        a, b = (rows[:, i, 4 + ports[i]] for i in (0, 1))
        require(np.array_equal(a >> 4, b >> 4) and np.array_equal(a & 3, (b >> 2) & 3) and
                np.array_equal(b & 3, (a >> 2) & 3), "Unmatched seam readings")
        accepted = (a >> 4) < 2
        readings = rows[accepted, :, 1]
        first, second = readings.T
        require(len(readings) > 0, "Missing enrolled controls")
        def signed(x):
            return score(int((x == 0).sum()), int((x == 1).sum()), True)
        pair = score(int(((first == 0) & (second == 0)).sum()),
                     int(((first == 1) & (second == 1)).sum()), True)
        candidates, changed = data["eligible"], data["treated"]
        require(len(candidates) and len(np.unique(candidates)) == len(candidates) and
                (rows[candidates, :, :2] == 0).all() and accepted[candidates].all() and
                (changed[:, :, 1] == 1).all() and (changed[:, 0, 4 + ports[0]] == 18).all() and
                (changed[:, 1, 4 + ports[1]] == 24).all(), "Insertion did not reach both observers")
        two_site = Counter(map(tuple, readings))
        # Actual counts for switching every eligible blank on the fixed cohort.
        switched = two_site.copy()
        switched[(0,0)] -= len(candidates)
        switched[(1,1)] += len(candidates)
        def entropy(counts):
            return -sum((v/len(readings))*log(v/len(readings)) for v in counts.values() if v)
        delta = entropy(switched)-entropy(two_site)
        fraction = len(candidates)/len(readings)
        relative = sum(k/len(readings)*log(k/two_site[word]) for word,k in switched.items() if k)
        linear = fraction * pair["slope_nats_per_probability"]
        require(abs(delta - (linear-relative)) < 1e-12, "Cap first law fails for sharp records")
        receiver = rows[accepted, 1]
        held = int((receiver[:, 0] == 1).sum())
        born = int(((receiver[:, 1] == 1) & (receiver[:, 0] != 1)).sum())
        require(held + born == int((second == 1).sum()), "Released-single origins disagree")
        blocks = []
        for seed_block in np.array_split(np.arange(N), 2):
            local = rows[seed_block[accepted[seed_block]], :, 1]
            blocks.append(score(int(np.all(local == 0, axis=1).sum()),
                                int(np.all(local == 1, axis=1).sum()), True))
        return {"switched_sources": tested, "isolated_sources": selected, "owners": selected[0],
                "blank_release": [0, 0], "formed_release": [1, 1],
                "completed_consensus_checks_per_arm": len(selected) * tested * tested,
                "consensus_observable": "For every isolated source, every observer received every origin and agreed with that origin's sharp preparation in both arms. The seam release and the changed origin distinguish the consensuses.",
                "unforced_seeds": N, "enrolled_unforced_seeds": len(readings), "kernel": str(data["kernel"]),
                "ordered_release_counts": {f"{l},{r}": n for (l,r),n in sorted(Counter(map(tuple, readings)).items())},
                "donor": signed(first), "receiver": signed(second), "enrolled_pair": pair,
                "pair_score_by_independent_seed_half": blocks,
                "receiver_signed_aperture_from_registered_effects": signed_aperture(int((second == 0).sum()), held, born),
                "eligible_native_insertions": len(candidates),
                "corroborated_single_new_seam_repairs": len(changed),
                "regional_entropy_change_switching_every_eligible_blank_nats": delta,
                "linear_modular_response_nats": linear, "relative_entropy_remainder_nats": relative,
                "finite_change_per_inserted_probability_nats": delta/fraction,
                "controls": "Selected one isolated strict repair in the archived source-switch cohort. Reference trials have fresh native preparations and enrollments. Both stations must book their common seam before the sharp terminal read."}


def tagged_slice():
    core = json.loads((HERE / "core-bookings.json").read_text())
    transfer = json.loads((HERE / "transfer-weight.json").read_text())
    stage = json.loads((HERE / "staged-motion.json").read_text())
    disk = json.loads(HEAT.read_text())["202"]
    birth = core["selected_pairs"][0]
    require(transfer["seed"] == core["seed"] and transfer["input_sha256"] == core["input_sha256"] and
            [transfer["candidate"], transfer["partner"]] == birth["endpoints"] and
            disk["center_offset"] == core["center_offset"] and disk["owners"] == core["stations_in_source_ball"],
            "Source or pooled reference differs")
    require(transfer["vacant_receiver"] in [r["peer_offset"] for r in birth["later_contacts_by_endpoint"][0]],
            "Receiver lacks a named contact")
    require(stage["core_bookings_sha256"] == digest(HERE / "core-bookings.json") and
            [stage["candidate"], stage["original_held_partner"], stage["vacant_receiver"]] ==
            [*birth["endpoints"], transfer["vacant_receiver"]], "Staged detector used a different source")
    tapped = stage["conditional_on_held_partner_Z"]
    require(tapped["upper"]["receiver_Z_at_write"] == {"lower":"1/2", "outside":"1/2", "upper":"0"} and
            tapped["lower"]["receiver_Z_at_write"] == {"lower":"0", "outside":"1/2", "upper":"1/2"},
            "Different calibrated stage effects")
    staged = {}
    for herald, output in (("upper","lower"),("lower","upper")):
        counts = tapped[herald]["receiver_Z_and_return_counts_clean_then_failed"]
        staged[output] = {"tag_seen": sum(counts[output]), "replicas": sum(map(sum, counts.values()))}
    order = [DOUBLE if x == 2 else VACANT for x in birth["formation_loads"]]
    law = single_pair_laws(order)["formed"]
    require(law[1,0] == sum(law.row(1)) > 0, "Upper partner fails to identify a charged lower release")
    # Randomized identity versus registered whole-stock exchange on post-release replicas.
    # The source and its partner are outside the receiving register in both arms.
    weights = {}
    for kind in ("charged", "neutral", "empty"):
        for meter in ("site", "bond"):
            tests = sorted((r for r in transfer["results"] if r["meter"] == meter and
                            r["input_at_assay_site"] == kind), key=lambda r: r["destination_lower_bias_half_units"])
            require(len(tests) == 3 and all(r["final_receiver"] == kind for r in tests),
                    "No calibrated receiver transfer")
            weights[meter + "_" + kind] = [r["weight_gain_half_units"]/2 for r in tests]
    require(weights["site_charged"] == weights["bond_charged"] == [1,0,-1] and
            all(v == [0,0,0] for k,v in weights.items() if not k.endswith("_charged")), "Drive controls failed")
    sharp = []
    for divisor in (4, 16, 64, 256, 1024):
        p = 1/divisor
        entropy = -p*log(p) - (1-p)*log1p(-p)
        sharp.append({"swap_probability": p, "receiver_entropy_nats": entropy,
                      "secant_nats": entropy/p, "slope_nats": log((1-p)/p)})
    # Terminal load census is a spatial mixture of sites, not a charge-resolving
    # repeated preparation at the target. Its carrier matches only the *sharp* read.
    counts = disk["terminal_counts_0_1_2"]
    seams = disk["internal_seams_by_terminal_load_pair"]["enrolled"]
    held = disk["initial_counts_0_1_2"][1]
    born = disk["owners_with_measured_change"]
    require(counts[1] == held + born, "Release census fails its formation count")
    return {"candidate_partner_receiver_offsets": [*birth["endpoints"],transfer["vacant_receiver"]],
            "native_write_transient_with_added_tag_meter": {"signed_counts": staged,
                "receiver_entropy_each_tag_nats": log(2),
                "charge_to_neutral_and_reverse_signed_relative_entropies": "+infinity",
                "signed_equal_prior_Jensen_Shannon_nats": log(2)/2,
                "occupancy_only_relative_entropy_both_directions": 0,
                "pure_blank_dilution_entropy": "H_binary(epsilon/2) at the write. The fully transferred stock gives H_binary(epsilon) at the added swap.",
                "stage_scope": "The added stage detector intervenes before quiet unwrite. The unobserved intermediate write returns the tag to its original site at service completion."},
            "pure_vacancy_reference": sharp, "zero_dilution_right_slope": "+infinity",
            "entropy_given_swap_command_nats": 0,
            "matched_neutral_tag_same_sharp_entropy": True,
            "gap_gains_for_destination_bias_minus_one_zero_plus_one": weights,
            "pooled_terminal_reference_owners": sum(counts),
            "local_vacancy_to_single": score(counts[0], counts[1]),
            "local_signed_aperture_from_registered_effects": signed_aperture(counts[0], held, born),
            "enrolled_two_vacancies_to_vacancy_and_single_unordered": score(seams["0-0"], seams["0-1"]),
            "intact_swap_pooled_unordered_pair_slope": 0,
            "note": "Pair score for two vacancies uses the separately prepared empty arm. An intact swap within the pair preserves its unordered release word. The seeded sharp disk census does not resolve either weak tag."}


def run():
    small = same_station()
    small["isolated_sources"] = [list(p) for p in small["isolated_sources"]]
    small["owners"] = list(small["owners"])
    completions = json.loads((HERE / "neutral-pair-threshold.json").read_text())["work_completions_in_apparatus_gaps"]
    return {"law": "Reciprocal Seam v3", "level202": tagged_slice(), "level1": small,
            "inputs_sha256": {p.name: digest(p) for p in (RECORDS, MATCHED, HEAT, HERE/"herald.json",
                HERE/"core-bookings.json", HERE/"transfer-weight.json", HERE/"staged-motion.json",
                HERE/"neutral-pair-threshold.json")},
            "compatible_charged_endpoint_energies_in_apparatus_gaps": [c["charged_endpoint"] for c in completions],
            "physical_rest_energy": None,
            "domain": "Entropy of specified observer readouts. Physical regional vacuum, proper ball stress kernel and independent rest threshold require separate calibration."}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--acquire", action="store_true")
    cli.add_argument("--tables", type=Path)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    if args.acquire:
        with TemporaryDirectory() as folder:
            acquire(Path(folder), args.tables)
    result = run()
    if args.verify:
        require(result == json.loads(RESULT.read_text()), "Deposited regional response differs")
        print("Verified the tagged insertion, isolated formation and native reference records.")
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
