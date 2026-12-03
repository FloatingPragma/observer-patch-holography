"""Do independently booked weak charge outcomes compensate across observer patches?"""

import argparse
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_09.witnessed_pair import (
    read_inputs,
)
from model.candidate_laws.reciprocal_seam.observer_tests.geometry.matched_material_disk import (
    read_shard,
    verify_file,
)


HERE = Path(__file__).resolve().parent
RUNS = HERE.parents[1] / "runs"
SIZES = (64, 256, 1024, 4096)
SHUFFLES = 999


def require(ok, message):
    if not ok:
        raise ValueError(message)


def terminal_choice(keys, seed, stream):
    """Replay the registered two-outcome detector draw using the source keys only."""

    def mix(words):
        words = (words ^ (words >> 30)) * np.uint64(0xBF58476D1CE4E5B9)
        words = (words ^ (words >> 27)) * np.uint64(0x94D049BB133111EB)
        return words ^ (words >> 31)

    keys = np.asarray(keys, dtype=np.uint64)
    channel = np.array([stream], dtype=np.uint64)
    return (
        mix(
            np.uint64(seed)
            ^ mix(keys + np.uint64(0x9E3779B97F4A7C15))
            ^ mix(channel + np.uint64(0xD1B54A32D192ED03))
        )
        & 1
    ).astype(int)


def read_charges(rows, graph, core, keys, seed):
    n = len(rows)
    sources = np.flatnonzero(
        core & (rows[:, 22] == 1) & (rows[:, 2] == 2) & ((rows[:, 34] & 3) == 2)
    )
    third = graph[sources, rows[sources, 23]]
    partner = graph[sources, rows[sources, 3]]
    eligible = (third < n) & (partner < n) & (partner != third)
    eligible[eligible] &= core[third[eligible]] & core[partner[eligible]]
    sources, third, partner = sources[eligible], third[eligible], partner[eligible]
    require(len(set(map(int, third))) == len(third), "Repeated active endpoint")
    r = rows[sources]
    reciprocal = graph[third] == sources[:, None]
    formation = graph[partner] == sources[:, None]
    require(
        np.all(reciprocal.sum(axis=1) == 1) and np.all(formation.sum(axis=1) == 1),
        "Route or original partner disagrees",
    )
    back = reciprocal.argmax(axis=1)
    birth = r[np.arange(len(r)), 4 + r[:, 3]]
    other_birth = rows[partner, 4 + formation.argmax(axis=1)]
    require(
        np.all((birth >> 4) == 1)
        and np.array_equal(
            other_birth, (birth & 240) | ((birth & 3) << 2) | ((birth >> 2) & 3)
        ),
        "Unmatched birth readers",
    )
    active = rows[third, 37 + back]
    require(
        np.array_equal(active, 16 + 2 * (r[:, 35] & 1) + (r[:, 36] & 1)),
        "Copied outcome mismatch",
    )
    require(
        np.array_equal(rows[partner, 45], r[:, 34] >> 2)
        and np.array_equal(rows[partner, 46], (r[:, 35] >> 1) + (r[:, 36] & 2)),
        "Partner outcome mismatch",
    )
    signed = 2 * (active.astype(int) & 1) - 1
    raw_signed = 2 * ((active.astype(int) >> 1) & 1) - 1
    raw_mismatches = int(
        np.count_nonzero(raw_signed != 2 * terminal_choice(keys[sources], seed, 54) - 1)
    )
    corrected_mismatches = int(
        np.count_nonzero(signed != 2 * terminal_choice(keys[sources], seed, 56) - 1)
    )
    passive = 2 * (rows[partner, 46].astype(int) >> 1) - 1
    idle = (r[:, 34] == 10) & (r[:, 29] == 0)
    return (
        keys[third],
        signed,
        raw_signed,
        {
            "eligible_receivers": len(signed),
            "negative_code_charge": int((signed < 0).sum()),
            "neutral_code_charge": int((signed > 0).sum()),
            "local_detector_draw_mismatches": {
                "raw": raw_mismatches,
                "chart_corrected": corrected_mismatches,
            },
            "idle_ZZ_paired_opposite": int((signed[idle] != passive[idle]).sum()),
            "idle_ZZ_paired_count": int(idle.sum()),
        },
    )


def patch_test(size, all_keys, addresses, signs, rng, shuffles=SHUFFLES):
    # A parent at depth d has exactly 4**d native child addresses, consecutive in this encoding.
    groups, population = np.unique(all_keys // size, return_counts=True)
    complete = groups[population == size]
    included = np.isin(addresses // size, complete)
    occupied, index, multiplicities = np.unique(
        addresses[included] // size, return_inverse=True, return_counts=True
    )
    observed = signs[included]
    total = len(observed)
    require(total > 1 and len(occupied) > 1, "Insufficient coverage")
    mean = observed.mean()
    # Conditional on the total and number of reads in each block, this normalizer
    # is the exact expectation of the numerator under uniform permutation.
    norm = (1 - mean**2) * np.dot(multiplicities, total - multiplicities) / (total - 1)

    def structure(values):
        residual = np.bincount(index, weights=values) - multiplicities * mean
        return float(np.dot(residual, residual) / norm)

    score = structure(observed)
    null = np.array([structure(rng.permutation(observed)) for _ in range(shuffles)])
    lo, hi = (
        (np.count_nonzero(null <= score) + 1) / (shuffles + 1),
        (np.count_nonzero(null >= score) + 1) / (shuffles + 1),
    )
    # Engineering sensitivity control. Arrange the observed set of signs within
    # fixed regions to give one of each where possible; preserve the total exactly.
    total_negatives = int((observed < 0).sum())
    ideal_negatives = multiplicities * (total_negatives / total)
    negatives = np.floor(ideal_negatives).astype(int)
    leftover = total_negatives - int(negatives.sum())
    largest_remainders = np.argsort(negatives - ideal_negatives, kind="stable")[
        :leftover
    ]
    negatives[largest_remainders] += 1
    balanced = multiplicities - 2 * negatives
    differences = balanced - multiplicities * mean
    strongest_compensation = np.dot(differences, differences) / norm
    return {
        "native_observers_per_patch": size,
        "complete_patches": len(complete),
        "occupied_patches": len(occupied),
        "compared_bookings": total,
        "structural_fluctuation_ratio": round(score, 6),
        "null_95_percent_interval": [
            round(float(q), 6) for q in np.quantile(null, [0.025, 0.975])
        ],
        "two_sided_randomization_p": min(1.0, 2 * min(lo, hi)),
        "balanced_sign_control_ratio": round(float(strongest_compensation), 6),
        "balanced_control_below_every_shuffle": bool(
            strongest_compensation < null.min()
        ),
    }


def compare(rows, graph, core, keys, level, seed):
    addresses, signs, raw_signs, eligibility = read_charges(
        rows, graph, core, keys, seed
    )
    rng = np.random.default_rng(741089 + level)
    selected = keys[core]
    result = [patch_test(size, selected, addresses, signs, rng) for size in SIZES]
    follow_up = {}
    if level == 202:
        # Post hoc checks on the strongest initial fluctuation. The two halves
        # share the original preparation; neither is a fresh production run.
        split = int(np.median(selected)) // 1024 * 1024
        low = addresses < split
        for name, key_set, sites, labels in (
            ("lower_addresses", selected[selected < split], addresses[low], signs[low]),
            (
                "upper_addresses",
                selected[selected >= split],
                addresses[~low],
                signs[~low],
            ),
            ("raw_comparator_same_bookings", selected, addresses, raw_signs),
            ("full_corrected_9999_shuffles", selected, addresses, signs),
        ):
            follow_up[name] = patch_test(1024, key_set, sites, labels, rng, 9999)
    return {
        "level": level,
        "reporting_sites_in_this_test": len(selected),
        **eligibility,
        "patch_comparisons": result,
        "post_hoc_1024_patch_diagnostics": follow_up,
    }


def central_readout(arrays, receipt):
    offset = int(receipt["observer_native_address"]) - int(receipt["key_offset_base"])
    keys = arrays["keys.u64"]
    index = int(np.searchsorted(keys, offset))
    require(index < len(keys) and keys[index] == offset, "Central address is absent")
    require(arrays["core-mask.u8"][index] == 1, "Central read overlaps the halo")
    row = arrays["rows.u8"][index]
    return {
        "native_key_offset": offset,
        "material_row_index": index,
        "material_payload_byte_2": int(row[2]),
        "terminal_status_byte_22": int(row[22]),
        "pair_axes_raw_and_corrected_bytes_34_36": row[34:37].tolist(),
        "three_incoming_terminal_copies_bytes_37_39": row[37:40].tolist(),
        "passive_partner_axis_and_outcomes_bytes_45_46": row[45:47].tolist(),
        "acquired_sharp_origins_through_version_3000": int(receipt["origin_count"]),
    }


def run(level202, level13):
    receipt = json.loads((RUNS / "level202-r3000/level202-central.json").read_text())
    arrays, hashes = read_inputs(level202, receipt)
    require(
        int(receipt["key_offset_base"]) % max(SIZES) == 0,
        "Parent labels would cross the key offset",
    )
    wide = compare(
        arrays["rows.u8"],
        arrays["neighbors.u32"],
        arrays["core-mask.u8"] == 1,
        arrays["keys.u64"],
        202,
        receipt["base_seed"],
    )
    wide["native_input_sha256"] = hashes
    wide["individual_central_observer"] = central_readout(arrays, receipt)
    identity = json.loads((RUNS.parent.parent / "reciprocal_seam_history/coupled_v2/level13-material-identity.json").read_text())
    require(identity["passed"], "Missing v3 material identity")
    verify_file(level13 / "manifest.json", identity["archived_manifest_sha256"])
    entry = json.loads((level13 / "manifest.json").read_text())["shards"][0]
    neighbors, rows = read_shard(level13 / entry["path"], entry)
    small = compare(
        rows,
        neighbors,
        np.ones(len(rows), bool),
        np.arange(len(rows)),
        13,
        identity["seed"],
    )
    small["material_first_shard_sha256"] = entry["sha256"]
    return {
        "readout": "A pooling of chart-corrected active weak-Z outcomes on distinct original bookings, indexed by the receiving station.",
        "shuffles_per_scale": SHUFFLES,
        "familywise_5_percent_Bonferroni_threshold": 0.05 / (2 * len(SIZES)),
        "level202_certified_core": wide,
        "level13_shard_zero": small,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("level202", type=Path)
    cli.add_argument("level13", type=Path)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = run(args.level202, args.level13)
    if args.verify:
        require(
            result == json.loads((HERE / "results.json").read_text()),
            "Stored result differs",
        )
    else:
        print(json.dumps(result, indent=2))
