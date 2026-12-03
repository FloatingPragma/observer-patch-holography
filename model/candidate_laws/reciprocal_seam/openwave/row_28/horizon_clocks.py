"""Check for a ranging residual in the actual booked out-and-back clock exposures."""

import argparse
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam.observer_tests.geometry.matched_material_disk import read_shard, verify_file


HERE = Path(__file__).resolve().parent
RUNS = HERE.parents[1] / "runs"


def clock_audit(rows, neighbors, keys=None, core=None):
    acquired = changed = inconsistent = paired_arms = 0
    charts, trials, exposures, residuals, hands = set(), set(), set(), set(), set()
    previous_family = -1
    for start in range(0, len(rows), 200_000):
        batch = rows[start:start+200_000]
        selected = batch[:,22] == 1
        if core is not None:
            selected &= core[start:start+len(batch)] == 1
        booked = batch[selected]
        if not len(booked):
            continue
        if not np.all((booked[:,47] == 1) & (booked[:,33] < 16)):
            raise ValueError("Uncertified booking or missing clock hand")
        source_indices = start + np.flatnonzero(selected)
        peer_indices = neighbors[source_indices, booked[:,23]]
        source_addresses = source_indices if keys is None else keys[source_indices]
        peer_addresses = peer_indices if keys is None else keys[peer_indices]
        families = source_addresses // 4
        if (not np.all(families == peer_addresses // 4) or
                not np.all(families[1:] > families[:-1]) or int(families[0]) <= previous_family):
            raise ValueError("Booked edges fail the one-distinct-edge-per-sibling-family check")
        previous_family = int(families[-1])
        trial = booked[:,29]
        if not np.all(trial < 157):
            raise ValueError("Unknown registered pulse word")
        p = np.where(trial == 0, 0, np.where(trial <= 24, np.where(trial%2 == 1, 1, 11), 2))
        raw = booked[:,40].astype(int) + 256*booked[:,41].astype(int)
        corrected = booked[:,42].astype(int) + 256*booked[:,43].astype(int)
        if not np.all((raw < 65535) & (corrected < 65535)):
            raise ValueError("Missing exposure on a booked comparison")
        same_route_residual = 2*raw-corrected-p
        acquired += len(booked)
        changed += int(np.count_nonzero(raw != corrected))
        inconsistent += int(np.count_nonzero(same_route_residual != 12))
        paired_arms += len(booked)
        charts.update(map(int, np.unique(booked[:,24])))
        trials.update(map(int, np.unique(trial)))
        exposures.update(map(int, np.unique(raw)))
        residuals.update(map(int, np.unique(same_route_residual)))
        hands.update(map(int, np.unique(booked[:,33])))
    return {"booked_sources": acquired, "sources_with_both_cohort_exposures": paired_arms,
            "distinct_disjoint_booked_links": acquired, "triangles_with_three_booked_sides": 0,
            "same_link_with_different_exposures": changed,
            "registered_chart_indices": len(charts), "registered_trial_indices": len(trials),
            "raw_exposure_settings": sorted(exposures), "measured_clock_click_patterns": sorted(hands),
            "residuals_in_units_of_pi_over_six": sorted(residuals),
            "residuals_different_from_two_swap_budget": inconsistent}


def run(slice_dir, sphere_dir):
    receipt = json.loads((RUNS/"level202-r3000/level202-central.json").read_text())
    slice_inputs = ("rows.u8", "core-mask.u8", "neighbors.u32", "keys.u64")
    for name in slice_inputs:
        verify_file(slice_dir/name, receipt["inputs_sha256"][name])
    n = receipt["buffered_owners"]
    rows = np.memmap(slice_dir/"rows.u8", dtype=np.uint8, shape=(n,48), mode="r")
    core = np.memmap(slice_dir/"core-mask.u8", dtype=np.uint8, shape=n, mode="r")
    neighbors = np.memmap(slice_dir/"neighbors.u32", dtype="<u4", shape=(n,3), mode="r")
    keys = np.memmap(slice_dir/"keys.u64", dtype="<u8", shape=n, mode="r")
    if int(receipt["key_offset_base"]) % 4:
        raise ValueError("Slice native-key base cuts a sibling family")
    identity = json.loads((RUNS.parent.parent / "reciprocal_seam_history/coupled_v2/level13-material-identity.json").read_text())
    if not identity["passed"] or identity["owners_compared_exhaustively"] != 20*4**13:
        raise ValueError("Missing registered v3 material provenance")
    verify_file(sphere_dir/"manifest.json", identity["archived_manifest_sha256"])
    entry = json.loads((sphere_dir/"manifest.json").read_text())["shards"][0]
    sphere_neighbors, sphere_rows = read_shard(sphere_dir/entry["path"], entry)
    return {"instrument": "Native clock's raw and chart-corrected returns at one booked sibling link in matched preparations.",
            "clock_combination": "2 * raw exposure - corrected exposure - applied trial pulse count",
            "level202_core": {"input_sha256": {name: receipt["inputs_sha256"][name] for name in slice_inputs},
                              **clock_audit(rows, neighbors, keys, core)},
            "level13_first_shard": {"material_sha256": entry["sha256"], "source_rows": len(sphere_rows),
                                    **clock_audit(sphere_rows, sphere_neighbors)}}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("level202_material", type=Path)
    parser.add_argument("level13", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = run(args.level202_material, args.level13)
    if args.verify:
        if result != json.loads((HERE/"horizon_clocks.json").read_text()):
            raise ValueError("Horizon clock audit differs")
    else:
        print(json.dumps(result, indent=2))
