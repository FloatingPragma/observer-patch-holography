"""Compare two native observers' expanding journal prefixes across the four entropy preparations.

Historical replay of the registered December 1 preparation. Its material detector and archive identifiers belong to that acquisition.
"""

import argparse
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
import json
from math import log
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np


HERE = Path(__file__).resolve().parent
RUNS = HERE / "../../runs"
ENTROPY = HERE / "../../../../../../experiment-atlas/data/rs3-fixed-route-entropy.json"
BUNDLE = HERE / "overlap_lens_readings.npz"
RESULT = HERE / "overlap_lens.json"
ABSENT = 65535


def acquire(receipt, runs, table):
    """Regenerate through each observer's seal and losslessly factor the four measured journals."""
    sys.path.insert(0, str((HERE / "../../../../..").resolve()))
    from model.candidate_laws.reciprocal_seam.experiments.neutral_current.native_preparation import (
        NativePreparation,
        build_table,
    )
    from model.candidate_laws.reciprocal_seam.particles.source_intervention import journals

    packed = {}
    with TemporaryDirectory() as directory:
        work = Path(directory)
        table = table or build_table(work)
        if sha256(table.read_bytes()).hexdigest() != receipt["inputs_sha256"]["calibration_table.bin"]:
            raise ValueError("Different native calibration")
        executable = work / "scheduled"
        subprocess.run(["c++", "-std=c++17", "-O3", runs / "scheduled.cpp", "-o", executable], check=True)
        for run in receipt["full_spheres"]:
            level = str(run["level"])
            scratch = work / level
            scratch.mkdir()
            native = NativePreparation(scratch, table, level=int(level), seed=run["seed"], release="20261201-coupled-v2")
            baseline, _ = journals(native, native.untreated, executable, scratch)
            if sha256(baseline.tobytes()).hexdigest() != run["baseline_first_receipts_array_sha256"]:
                raise ValueError("The native baseline differs from the published journals")
            self_readings, hashes = [], []
            for bits in product((0, 1), repeat=2):
                settings = {}
                for (a, b), bit in zip(run["seams"], bits, strict=True):
                    settings[a] = (2 * bit, -1, -1, -1)
                    settings[b] = (2 - 2 * bit, -1, -1, -1)
                journal, commits = journals(native, native.run(settings), executable, scratch)
                if commits != run["productive_commits_each_preparation"]:
                    raise ValueError("Wrong number of productive repairs")
                own = ((journal.diagonal() >> 2) & 3).astype("u1")
                if not np.array_equal(journal, expand(baseline, own)):
                    raise ValueError(
                        "A receiving observer reports a different sharp value or arrival metadata"
                    )
                hashes.append(sha256(journal.tobytes()).hexdigest())
                self_readings.append(own)
            packed["self_" + level] = np.array(self_readings)
            packed["digests_" + level] = np.array(hashes)
    return packed


def expand(baseline, self_readings):
    values = np.asarray(self_readings, dtype="<u2") << 2
    return np.where(baseline == ABSENT, ABSENT, (baseline & 0xFFF3) | values).astype("<u2")


def lens_fraction(separation_over_radius):
    x = separation_over_radius
    return (4 + x) * (2 - x) ** 2 / 16


def inverse_lens(fraction):
    low, high = 0.0, 2.0
    for _ in range(55):
        mid = (low + high) / 2
        if lens_fraction(mid) > fraction:
            low = mid
        else:
            high = mid
    return (low + high) / 2


def relational_triangles(balls, depth, receiver):
    """Use only regularly populated balls, including a held zero-overlap pair."""
    full = [i for i, ball in enumerate(balls) if len(ball) == 4]
    two_steps = Counter()
    failed = 0
    witness = None
    for i, j in combinations(full, 2):
        if depth[i, j] == 2:
            two_steps[len(balls[i] & balls[j])] += 1
        if depth[i, j] != 3 or balls[i] & balls[j]:
            continue
        for k in full:
            if {depth[i, k], depth[k, j]} != {1, 2}:
                continue
            sizes = [len(balls[i] & balls[k]), len(balls[k] & balls[j])]
            if sorted(sizes) != [1, 2]:
                continue
            failed += 1
            if witness is None and receiver in (i, k, j):
                witness = {
                    "centers": [i, k, j],
                    "origin_sets": [sorted(balls[s]) for s in (i, k, j)],
                    "intersection_sizes_in_ik_kj_ij_order": [*sizes, 0],
                }
    # The cubic decreases strictly from 1 to 0 on [0,2). These rational brackets suffice
    # to contradict triangle inequality without relying on the numerical inverse.
    x50, x25 = Fraction(7, 10), Fraction(9, 8)
    if not (
        lens_fraction(x50) < Fraction(1, 2)
        and lens_fraction(x25) < Fraction(1, 4)
        and x50 + x25 < 2
        and witness is not None
    ):
        raise ValueError("The held third lens no longer supplies the exact triangle obstruction")
    return {
        "separations_in_radius_units_for_half_and_quarter_overlap": [
            round(inverse_lens(q), 9) for q in (0.5, 0.25)
        ],
        "two_step_four_origin_ball_pairs_by_intersection_size": {str(k): v for k, v in two_steps.items()},
        "held_zero_overlap_pair_minimum_separation_in_radius_units": 2,
        "sum_of_two_inferred_separations_strict_upper_bound_exact": str(x50 + x25),
        "number_of_distinct_endpoint_pairs_and_intermediates_failing_triangle": failed,
        "named_witness": witness,
    }


def unit_lenses(depth, receiver):
    balls = [set(np.flatnonzero(row <= 1).tolist()) for row in depth]
    selected = []
    example = None
    for center, ball in enumerate(balls):
        peers = sorted(ball - {center})
        if len(peers) != 3 or any(ball & balls[j] != {center, j} for j in peers):
            continue
        selected.append(center)
        if center == receiver:
            example = {
                "center": center,
                "own_origins": sorted(ball),
                "shared_origins_by_partner": {str(j): sorted(ball & balls[j]) for j in peers},
            }
    if example is None:
        raise ValueError("The entropy observer no longer supplies the three-lens control")
    # For each center these lenses count the center three times and every other ball origin once.
    # Any nonnegative additive origin volumes give mean fraction (V + 2 w_center)/(3 V).
    x = Fraction(1)  # separation divided by the common radius
    euclidean_fraction = lens_fraction(x)
    if euclidean_fraction >= Fraction(1, 3):
        raise AssertionError("Expected separate lens fractions")
    return {
        "number_of_three_peer_centers_with_only_two_origins_per_lens": len(selected),
        "entropy_observer": example,
        "equal_origin_weight_fraction": "1/2",
        "arbitrary_nonnegative_additive_weights_mean_fraction_lower_bound": "1/3",
        "Euclidean_congruent_three_balls_at_separation_equal_to_radius": str(euclidean_fraction),
        "equal_origin_weight_free_separation_test": relational_triangles(balls, depth, receiver),
    }


def entropy(counts):
    n = sum(counts)
    return -sum(k / n * log(k / n) for k in counts if k)


def opposite_seams(depth, arms, run):
    # Require both endpoints of one seam, and neither endpoint of the other seam at that version.
    # At such a pair the two short histories independently identify the two registered orientations.
    seams = [set(s) for s in run["seams"]]
    receiver = run["observer"]
    counts, involving_receiver, witnesses = Counter(), Counter(), {}
    present = depth != (ABSENT >> 4)
    last = int(depth[present].max())
    for version in range(1, last + 1):
        balls = [set(np.flatnonzero(d <= version).tolist()) for d in depth]
        groups = [
            [i for i, ball in enumerate(balls) if seams[k] <= ball and ball.isdisjoint(seams[1 - k])]
            for k in (0, 1)
        ]
        for i, j in product(*groups):
            shared = sorted(balls[i] & balls[j])
            category = "intersecting" if shared else "disjoint"
            counts[category] += 1
            if receiver in (i, j):
                involving_receiver[category] += 1
            label = ("entropy_observer_" if receiver in (i, j) else "first_other_") + category
            if label in witnesses:
                continue
            if depth[i, j] != depth[j, i]:
                raise ValueError("The named separation is not reciprocal")
            words = []
            for arm in arms:
                loads = (arm >> 2) & 3
                if not np.array_equal(loads[i, shared], loads[j, shared]):
                    raise ValueError("Shared-origin prediction failed")
                word = []
                for reader, (left, right) in zip((i, j), run["seams"], strict=True):
                    if (
                        left not in balls[reader]
                        or right not in balls[reader]
                        or int(loads[reader, left]) + int(loads[reader, right]) != 2
                    ):
                        raise ValueError("One of the two seam readings cannot be corroborated")
                    word.append(int(loads[reader, left]) // 2)
                words.append(tuple(word))
            panels = []
            for setting in run["readings"]:
                expected = setting["receiver_joint_counts_00_01_10_11"]
                observed = Counter()
                for word, weight in zip(words, expected, strict=True):
                    observed[word] += weight
                hist = [observed[word] for word in product((0, 1), repeat=2)]
                if hist != expected:
                    raise ValueError(
                        "The partial views disagree with the registered complete two-seam reading"
                    )
                a, b, c, d = hist
                mutual = entropy([a + b, c + d]) + entropy([a + c, b + d]) - entropy(hist)
                panels.append(
                    {
                        "setting": setting["probability_same_orientation"],
                        "pair_counts": hist,
                        "conditional_second_equals_first_given_first_zero_or_one": [
                            str(Fraction(a, a + b)),
                            str(Fraction(d, c + d)),
                        ],
                        "two_measured_bits_mutual_information_nats": round(mutual, 12),
                    }
                )
            witnesses[label] = {
                "observers": [i, j],
                "journal_version": version,
                "separation_by_reciprocal_first_arrival": int(depth[i, j]),
                "own_origin_counts": [len(balls[i]), len(balls[j])],
                "shared_origin_ids": shared,
                "shared_load_predictions_checked_across_four_arms": 4 * len(shared),
                "pair_readings": panels,
            }
    return {
        "all_joint_journal_versions_checked": [1, last],
        "pair_version_counts": dict(counts),
        "pair_version_counts_involving_entropy_observer": dict(involving_receiver),
        "witnesses": witnesses,
    }


def aperture(history, i, j, version, exclude):
    left, right = history[i], history[j]
    common = np.flatnonzero((left >> 4 == version) & (right >> 4 == version))
    return [(int(s), int(left[s]) & 3, int(right[s]) & 3) for s in common if s not in exclude]


def near_source_apertures(path):
    """Compare two separated receivers around a switched source; a changed enrollment checks sensitivity."""
    nonempty = shared = changed = panels = changed_control = source_readings = 0
    witness = None
    with np.load(path, allow_pickle=False) as archive:
        baseline = archive["first_receipts"]
        control = archive["alternate_enrollment_history"]
        single = archive["histories"][0]
        for source, (low, high) in enumerate(single):
            # The changed initial sharp inventory is independently visible at every receiver.
            if not np.all(((low[:, source] >> 2) & 3) == 0) or not np.all(
                ((high[:, source] >> 2) & 3) == 2
            ):
                raise ValueError("The local source contrast was not recorded throughout the sphere")
            source_readings += len(low)
            peers = np.flatnonzero((baseline[:, source] >> 4) == 1)
            for i, j in combinations(peers.tolist(), 2):
                for version in (1, 2, 3):
                    exclude = {i, j, source}
                    before, after = (aperture(h, i, j, version, exclude) for h in (low, high))
                    panels += 1
                    nonempty += bool(before or after)
                    shared += len(before)
                    changed += before != after
                    changed_control += aperture(baseline, i, j, version, exclude) != aperture(
                        control, i, j, version, exclude
                    )
                    if before and (witness is None or source == 13 and witness["switched_source"] != 13):
                        witness = {
                            "switched_source": source,
                            "receiver_pair": [i, j],
                            "receiver_version": version,
                            "origin_and_two_ingress_slots_in_low_and_high_arms": [before, after],
                        }
    return {
        "full_source_switches": len(single),
        "source_receiver_pairs_reporting_the_two_unit_contrast": source_readings,
        "pairs_with_a_distinct_receiving_observer": source_readings - len(single),
        "source_receiver_pair_version_panels": panels,
        "panels_with_at_least_one_external_common_origin": nonempty,
        "such_origin_visits_in_low_arms": shared,
        "changed_aperture_identity_or_slots": changed,
        "changed_apertures_with_alternate_native_seed_at_same_named_stations": changed_control,
        "scope": "Equal first-receipt versions and the two reported ingress slots for external origins, at two distinct observers one enrolled step from the source. All three names are excluded as origins. An alternate enrollment is an instrument-sensitivity control.",
        "native_source_observations_sha256": sha256(path.read_bytes()).hexdigest(),
        "witness": witness,
    }


def measure(receipt, runs, packed, source_readings):
    results = []
    for run in receipt["full_spheres"]:
        level = str(run["level"])
        path = runs / f"level{level}-seed{run['seed']}.npz"
        digest = sha256(path.read_bytes()).hexdigest()
        if digest != receipt["inputs_sha256"][f"v3/runs/{path.name}"]:
            raise ValueError("Wrong sphere release")
        with np.load(path, allow_pickle=False) as archive:
            baseline = archive["first_receipts"]
        arms = [expand(baseline, values) for values in packed["self_" + level]]
        hashes = [sha256(arm.tobytes()).hexdigest() for arm in arms]
        if hashes != packed["digests_" + level].tolist():
            raise ValueError("Reconstructed native journals disagree with four acquired SHA256s")
        depth = baseline >> 4
        own = packed["self_" + level]
        # Each origin's complete sharp distribution is independent of the ensemble weight. This
        # includes fixed inventories at unaffected origins and any single-origin energy estimator.
        one_origin = np.stack([own == value for value in (0, 1, 2)])
        if not np.array_equal(
            one_origin[:, 0] + one_origin[:, 3].astype(int),
            one_origin[:, 1] + one_origin[:, 2].astype(int),
        ):
            raise ValueError("Changing two-seam correlation changes a one-origin sharp marginal")
        results.append(
            {
                "level": int(level),
                "seed": run["seed"],
                "archives_sha256": digest,
                "native_journal_sha256_by_word_00_01_10_11": hashes,
                "entropy_seams": run["seams"],
                "unchanged_one_origin_sharp_distributions_across_all_four_portfolios": len(baseline),
                "unchanged_reachable_receiver_origin_pairs_per_arm": int((baseline != ABSENT).sum()),
                "unit_ball_lenses": unit_lenses(depth, run["observer"]),
                "opposite_seam_comparison": opposite_seams(depth, arms, run),
            }
        )
    return {
        "construction": "Each observer compares its named initial sharp readings through its own journal version. Common versions count receipts and make no proper-time synchronization assumption. The four deterministic native preparations and their registered portfolio weights give the conditional probabilities.",
        "lenses": "A lens consists of the origin identities present in both prefixes. Each verified common-origin prediction concerns its sharp load value. Mutual information concerns the two specified seam bits.",
        "physical_scope": "The Euclidean lens test applies if a receipt step defines a proper ball radius, adjacent centers are that radius apart, and a common nonnegative additive weight per named origin measures volumes of both balls and intersections. The count-based inversion also tests freely assigned separations when origins have equal weights. Arrival-based separations and lens memberships agree across these preparations. The test does not determine a proper distance, curvature, gravitational stress or mass.",
        "full_spheres": results,
        "independent_sharp_source_contrast": near_source_apertures(source_readings),
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument(
        "--acquire", action="store_true", help="Regenerate the four full native journals per level"
    )
    cli.add_argument(
        "--tables", type=Path, help="Reuse a registered native response table during acquisition"
    )
    cli.add_argument("--entropy-receipt", type=Path, default=ENTROPY)
    cli.add_argument("--runs", type=Path, default=RUNS)
    cli.add_argument("--source-readings", type=Path, default=HERE / "exterior-source-observations.npz")
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    receipt = json.loads(args.entropy_receipt.read_text())
    if args.acquire:
        data = acquire(receipt, args.runs, args.tables)
        if not args.verify:
            np.savez_compressed(BUNDLE, **data)
    with np.load(BUNDLE, allow_pickle=False) as packed:
        if args.acquire and args.verify and any(not np.array_equal(data[k], packed[k]) for k in data):
            raise ValueError("Fresh native measurements differ from the deposit")
        result = measure(receipt, args.runs, packed, args.source_readings)
    if args.verify:
        if json.loads(json.dumps(result)) != json.loads(RESULT.read_text()):
            raise ValueError("Intersections or joint entropy comparisons differ from the deposit")
        print(
            "Verified cross-observer sharp predictions, seam correlations and the three-lens bound on both levels."
        )
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
