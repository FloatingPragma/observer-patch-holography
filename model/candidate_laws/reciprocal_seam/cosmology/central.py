"""Measure the Level 202 central journals and audit their growth against a static enrolled graph.

From the RER root run python -m model.candidate_laws.reciprocal_seam.cosmology.central OBSERVATIONS OUTPUT.
Streams the primary files. The static graph audit keeps compact integer labels per buffered owner in memory.
"""
import argparse
import csv
import json
import math
from pathlib import Path

import numpy as np

from .. import RELEASE
from ..runs.read_selected import packed_blocks
from ..runs.verify_slice_journal import digest, require, verify

HERE = Path(__file__).resolve().parent
RADII = (2582, 3000, 7904)
BLOCK = 262144


def checked(archive, manifest, name):
    path = archive / name
    entry = manifest["files"][name]
    require(path.stat().st_size == entry["bytes"] and digest(path) == entry["sha256"],
            f"Registered file failed verification: {name}")
    return path


def check_run(archive, catalogue, radius, kernels, previous):
    name = f"level202-r{radius}"
    reference = catalogue[name]
    path = archive / reference["manifest"]
    manifest_hash = digest(path)
    require(manifest_hash == reference["manifest_sha256"], "Catalogue manifest mismatch")
    run = json.loads(path.read_bytes())
    require(run["release"] == RELEASE and run["run"] == name and
            [run[k] for k in ("native_kernel_sha256", "electric_kernel_sha256")] == kernels,
            "Different law or kernel")
    receipt_path = checked(archive, run, run["receipt"])
    receipt = json.loads(receipt_path.read_bytes())
    geometry = json.loads(checked(archive, run, name + "/material/geometry.json").read_bytes())
    electric = json.loads(checked(archive, run, name + "/material/electric-summary.json").read_bytes())
    flux = checked(archive, run, name + "/material/electric.i8")
    require(electric["release"] == receipt["release"] == receipt["base_release"] == RELEASE and
            electric["producer_sha256"] == kernels[1] and electric["seed"] == run["seed"] == receipt["base_seed"] and
            electric["electric_sha256"] == run["files"][name + "/material/electric.i8"]["sha256"] == run["electric_sha256"] and
            electric["unit"] == "e/3" and electric["record_bytes"] == 8 and
            electric["owners"] == geometry["owners"] == run["owners"] and
            electric["reported_owners"] == geometry["core"] == run["reporting_owners"] and
            geometry["center"] == receipt["observer_native_address"] and
            run["origin_count"] == receipt["origin_count"] and
            run["last_exact_version"] == receipt["last_exact_version"] == radius == geometry["core_radius"] and
            not run["closure_certified"] and not receipt["closure_certified"] and
            flux.stat().st_size == 8*run["owners"], "Electric preparation or central scope differs")
    for field, checksum in electric["input_sha256"].items():
        require(checksum == run["files"][name + "/material/" + field]["sha256"], "Flux input ancestry differs")
    journal = archive / run["journal"]
    require(run["files"][run["journal"]]["sha256"] == receipt["journal_file_sha256"],
            "Journal not linked to run manifest")
    audit = verify(receipt_path, journal, receipt_path.parent / receipt["route"], previous)
    index_path = checked(archive, run, f"api/{name}/versions.json")
    index = json.loads(index_path.read_bytes())
    require(index["observer"] == geometry["center"] and index["key_offset_base"] == geometry["address_base"],
            "Independent version index used a different centre")
    offsets = np.array(index["offsets"], dtype=np.int64)
    require(len(offsets) == radius+2 and offsets[0] == 0 and offsets[-1] == run["origin_count"],
            "Incomplete independent version index")
    summary = {
        "run": name, "manifest_sha256": manifest_hash, "receipt_sha256": digest(receipt_path),
        "electric_sha256_verified": electric["electric_sha256"], "flux_shot": electric["shot"],
        "version_index_sha256": digest(index_path), "core_radius_native_hops": radius,
        "halo_rings": geometry["halo_rings"], "reporting_owners": run["reporting_owners"], "journal_audit": audit,
    }
    return run, receipt, geometry, offsets, summary


def decode_census(journal, receipt, geometry, native_keys):
    last = receipt["last_exact_version"]
    arrivals = np.zeros((last+1, 12), dtype=np.int64)
    depth = np.full(geometry["owners"], last+1, dtype=np.uint16)
    kind = np.full(geometry["owners"], 255, dtype=np.uint8)
    cursor = 0
    for keys, versions, kinds in packed_blocks(journal, receipt["origin_count"]):
        upper = int(np.searchsorted(native_keys, keys[-1], side="right"))
        ids = np.searchsorted(native_keys[cursor:upper], keys) + cursor
        require(native_keys[ids] == keys, "Journal origin is missing from native chart")
        depth[ids] = versions
        kind[ids] = kinds
        cursor = upper
        port, load = np.divmod(kinds, 4)
        labels = versions*12 + port*3 + load
        arrivals += np.bincount(labels, minlength=(last+1)*12).reshape(-1, 12)
    return arrivals.reshape(last+1, 4, 3), depth, kind


def static_certificate(archive, run, geo, depth, kind):
    """Verify the clipped shortest distance and least-ingress equations from bilateral offers."""
    n = geo["owners"]
    cutoff = run["last_exact_version"]
    outside = cutoff+1
    folder = run["run"] + "/material/"
    home = np.memmap(checked(archive, run, folder+"rows.u8"), mode="r", dtype="u1", shape=(n, 48))
    graph = np.memmap(checked(archive, run, folder+"neighbors.u32"), mode="r", dtype="<u4", shape=(n, 3))
    reverse = np.memmap(checked(archive, run, folder+"reverse.u8"), mode="r", dtype="u1", shape=(n, 3))
    core = np.memmap(checked(archive, run, folder+"core-mask.u8"), mode="r", dtype="u1", shape=n)
    offers = np.empty(n, dtype="u1")
    for start in range(0, n, BLOCK):
        span = slice(start, min(start+BLOCK, n))
        home_rows = home[span]
        offers[span] = home_rows[:, 7]
        recorded = depth[span] < outside
        require(core[span][recorded] == 1, "Uncertified origin reached the journal")
        require(home_rows[core[span] == 1, 47] == 1, "Uncertified primary record in the core")
        require(home_rows[recorded, 0] == kind[span][recorded] % 4, "Wrong origin load")
    admitted = np.zeros(n, dtype="u1")
    halo_arrival = outside+1
    for start in range(0, n, BLOCK):
        ids = np.flatnonzero(core[start:start+BLOCK]) + start
        lengths = depth[ids]
        predicted = np.full(len(ids), outside, dtype=np.uint16)
        first_slot = np.full(len(ids), 3, dtype="u1")
        for slot in range(3):
            peers = graph[ids, slot]
            back = reverse[ids, slot]
            require((peers < n) & (back < 3), "Missing core peer")
            require(graph[peers, back] == ids, "Unpaired core gateway")
            mutual = ((offers[ids] >> slot) & (offers[peers] >> back) & 1).astype(bool)
            admitted[ids] |= mutual.astype("u1") << slot
            lengths_via_peer = depth[peers]+1
            np.minimum(predicted, lengths_via_peer, where=mutual, out=predicted)
            predecessor = mutual & (lengths == lengths_via_peer) & (lengths < outside)
            # At one hop, the reciprocal port number belongs to the centre.
            candidate_slot = np.where(depth[peers] == 0, back, kind[peers]//4)
            np.minimum(first_slot, candidate_slot, where=predecessor, out=first_slot)
            bordering = mutual & (core[peers] == 0)
            if bordering.any():
                halo_arrival = min(halo_arrival, int(lengths[bordering].min())+1)
        predicted[ids == geo["center_index"]] = 0
        require(predicted == lengths, "Fixed enrolled graph disagrees on an arrival or omitted origin")
        seen = lengths < outside
        require(first_slot[seen] == kind[ids][seen]//4, "Fixed enrolled graph disagrees on the native ingress")
    require(halo_arrival == outside, "Boundary prefix differs under the static graph")
    return {
        "eligible_ingress_control": eligible_ingress(graph, admitted, depth, kind, geo["center_index"], cutoff),
        "method": "One root at d=0. Every other reporting owner satisfies d=min(K+1, 1+min d(peer)) over mutually enrolled gateways, where K is the certified cutoff. Unknown origins are assigned K+1. The recorded load matches its home preparation. The least central ingress is the minimum over shortest-path predecessors at d−1, with the reciprocal port at the centre as the one-hop base case.",
        "fixed_graph_reporting_owners_checked": run["reporting_owners"],
        "distinct_arrivals_with_origin_load_distance_and_ingress_matched": run["origin_count"],
        "unreported_core_owners_checked": run["reporting_owners"]-run["origin_count"],
        "first_reachable_halo_version": halo_arrival,
        "fixed_full_core_count_at_all_versions": run["reporting_owners"],
        "fixed_first_version_cohort_size_at_all_later_versions": int(np.count_nonzero(depth <= 1)),
    }


def eligible_ingress(graph, admitted, depth, kind, root, cutoff):
    """Propagate *all* equally early first gateways, in increasing distance from the centre."""
    order = np.argsort(depth, kind="stable")
    offsets = np.r_[0, np.cumsum(np.bincount(depth))]
    masks = np.zeros(len(depth), dtype="u1")
    for slot, peer in enumerate(graph[root]):
        if admitted[root] & (1 << slot):
            require(depth[peer] == 1, "Missing one-hop receiver")
            masks[peer] = 1 << slot
    # Index each nonempty mask by its least eligible slot.
    least = np.array([3, 0, 1, 0, 2, 0, 1, 0], dtype="u1")
    counts = np.zeros(8, dtype=np.int64)
    for d in range(1, cutoff+1):
        ids = order[offsets[d]:offsets[d+1]]
        if d > 1:
            options = np.zeros(len(ids), dtype="u1")
            for slot in range(3):
                peers = graph[ids, slot]
                usable = ((admitted[ids] & (1 << slot)) != 0) & (depth[peers] == d-1)
                options |= np.where(usable, masks[peers], 0)
            masks[ids] = options
        options = masks[ids]
        require((options > 0) & (least[options] == kind[ids]//4),
                "Shortest path options disagree with certified native ingress")
        counts += np.bincount(options, minlength=8)
    masks_with_counts = [(i, int(counts[i])) for i in range(1, 8)]
    unique = [int(counts[1 << slot]) for slot in range(3)]
    eligible = [sum(n for mask, n in masks_with_counts if mask & (1 << slot)) for slot in range(3)]
    reverse_preference = [sum(n for mask, n in masks_with_counts if mask.bit_length()-1 == slot)
                          for slot in range(3)]
    equal_share = [sum(n/mask.bit_count() for mask, n in masks_with_counts if mask & (1 << slot))
                   for slot in range(3)]
    return {"method": "For every nonlocal origin, union the eligible first gateways of all enrolled predecessors one distance level nearer the centre. A one-hop origin contributes the gateway connecting it to the centre. Every candidate path has the observed arrival length. The lowest eligible slot reproduces each archived supplier.",
            "nonlocal_origins": int(counts.sum()), "origins_with_multiple_equally_early_gateways": int(counts.sum()-sum(unique)),
            "eligible_set_counts": [{ "slots": [s for s in range(3) if mask & (1 << s)], "origins": n}
                                    for mask, n in masks_with_counts],
            "only_eligible_origin_counts_by_slot": unique, "any_eligible_origin_counts_by_slot": eligible,
            "archived_lowest_slot_counts": [sum(n for mask, n in masks_with_counts if least[mask] == slot)
                                            for slot in range(3)],
            "counterfactual_highest_slot_counts": reverse_preference,
            "equal_split_over_eligible_gateways": equal_share,
            "scope": "Changing the tie convention in postprocessing preserves every arrival version, prepared load and cumulative count. It changes which equally early supplier would receive credit. The three gateway labels carry no calibrated sky direction or photon temperature."}


def growth_windows(total):
    windows = []
    for a, b in [(64, 128), (128, 256), (256, 512), (512, 1024), (1024, 2048), (2048, 4096),
                 (1976, 3952), (3952, 7904), (5928, 7904), (2582, 3000), (3000, 7904)]:
        growth = math.log(total[b]/total[a])
        dimension = growth/math.log(b/a)
        windows.append({
            "start": a, "end": b, "origins_start": int(total[a]), "origins_end": int(total[b]),
            "count_ratio": round(total[b]/total[a], 12), "count_log_log_slope": round(dimension, 12),
            "round_radius_log_log_slope": round(dimension/2, 12),
            "flat_ball_volume_log_log_slope": round(1.5*dimension, 12),
            "mean_new_origins_per_version": (int(total[b])-int(total[a]))/(b-a),
            "log_count_rate_per_version": growth/(b-a), "log_round_radius_rate_per_version": growth/(2*(b-a)),
            "log_flat_ball_volume_rate_per_version": 1.5*growth/(b-a),
            "log_cube_root_count_rate_per_version": growth/(3*(b-a)),
        })
    return windows


def observables(archive, destination):
    catalogue_path = archive / "catalogue.json"
    catalogue = json.loads(catalogue_path.read_bytes())
    supplement = json.loads((archive/"supplementary.json").read_bytes())
    sources = json.loads((archive/"sources.json").read_bytes())
    require(catalogue["release"] == supplement["release"] == sources["release"] == RELEASE, "Wrong data release")
    require(catalogue["runs"].keys().isdisjoint(supplement["runs"]), "Conflicting catalogue entries")
    entries = catalogue["runs"] | supplement["runs"]
    names = ["coupled_run.cpp", "electric_run.cpp"]
    kernels = [digest(HERE.parent/"coupled"/name) for name in names]
    for name, checksum in zip(names, kernels, strict=True):
        require(sources["scientific_files_sha256"]["rer/model/candidate_laws/reciprocal_seam/coupled/" + name] == checksum,
                "Checked-out producer does not match release source")
    runs, indices = [], []
    earlier = None
    for radius in RADII:
        run, receipt, geo, offsets, summary = check_run(archive, entries, radius, kernels, earlier)
        indices.append(offsets)
        runs.append(summary)
        earlier = archive / run["receipt"]
    keys = np.memmap(checked(archive, run, run["run"]+"/material/keys.u64"), mode="r", dtype="<u8")
    require(len(keys) == geo["owners"], "Wrong key inventory")
    for start in range(1, len(keys), BLOCK):
        stop = min(start+BLOCK, len(keys))
        require(keys[start:stop] > keys[start-1:stop-1], "Native keys are not ordered")
    require(int(keys[geo["center_index"]]) + int(geo["address_base"]) == int(geo["center"]),
            "Native chart is centred at a different observer")
    cube, depth, kinds = decode_census(archive/run["journal"], receipt, geo, keys)
    shells = cube.sum(axis=(1, 2))
    total = np.cumsum(shells)
    for offsets in indices:
        require(offsets[1:] == total[:len(offsets)-1], "Published index differs from decoded arrival counts")
    control = static_certificate(archive, run, geo, depth, kinds)

    snapshots = []
    for k in [0, 1, 2, 3, 4, 8, 16, 24, 64, 128, 256, 512, 1024, 1976, 2048, 2582, 3000, 3952, 4096, 5928, 7904]:
        count = int(total[k])
        snapshots.append({"version": k, "origins": count, "new_origins": int(shells[k]),
                          "round_radius_in_units_of_first_record": round(math.sqrt(count), 9),
                          "flat_ball_volume_in_units_of_first_record": round(count**1.5, 9)})
    a, b, target = 1976, 3952, 7904
    ratio = total[b]/total[a]
    power_prediction = total[b]*(target/b)**(math.log(ratio)/math.log(b/a))
    exponential_prediction = total[b]*ratio**((target-b)/(b-a))
    destination.mkdir(parents=True, exist_ok=True)
    series = destination/"central-series.tsv"
    with series.open("w") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["version", "new_origins", "cumulative_origins", "new_vacant", "new_single", "new_double",
                         "new_ingress_0", "new_ingress_1", "new_ingress_2", "new_home"])
        for k in range(len(shells)):
            writer.writerow([k, shells[k], total[k], *cube[k].sum(axis=0), *cube[k].sum(axis=1)])
    result = {
        "release": RELEASE, "catalogue_sha256": digest(catalogue_path), "supplementary_catalogue_sha256": digest(archive/"supplementary.json"), "sources_sha256": digest(archive/"sources.json"),
        "source_kernel_sha256": dict(zip(names, kernels, strict=True)),
        "observer_native_address": geo["center"], "seed": run["seed"], "runs": runs,
        "record_definition": "N(k) counts distinct originating observers whose initial sharp load the centre retained by version k. Every nonlocal record identifies its supplier and the supplier’s preceding version. Counts are exact for the deposited prefix. The three cuts are nested readings of the same history.",
        "round_screen_convention": "Set A(k)=N(k)*A_cell. Assigning this learned patch the area of a complete round sphere bounding a flat ball gives R(k)/R(0)=N(k)^(1/2) and V(k)/V(0)=N(k)^(3/2). The whole-horizon theorem applies to the complete carrier. The evolving collection of received reports still requires its own mapping to closed physical spheres.",
        "count_volume_convention": "Giving each origin one constant volume unit gives V_count=N and a relative linear size N^(1/3). A proper three-volume, a comoving rest slice and proper time per version need independent observer calibrations.",
        "earliest_preparation": {"home_count": int(total[0]), "home_sharp_load": int(np.argmax(cube[0, 3])),
                  "first_shared_version": 1, "distinct_origins_at_first_shared_version": int(total[1]),
                  "component_lower_bound_on_initial_originating_observers_from_full_prefix": int(total[-1]),
                  "carrier_cells_fixed_by_level": str(20*4**202),
                  "interpretation": "Each later report preserves an existing originating observer’s prepared load. Inferring an initial proper diameter or a cosmic creation time requires additional geometric and clock measurements."},
        "fixed_geometry_control": control, "snapshots": snapshots, "growth_windows": growth_windows(total),
        "late_endpoint_holdout": {"fit_versions": [a, b], "forecast_version": target, "observed": int(total[target]),
              "power_law_prediction": float(power_prediction), "power_law_relative_error": float(power_prediction/total[target]-1),
              "constant_log_count_rate_prediction": float(exponential_prediction),
              "constant_log_count_rate_relative_error": float(exponential_prediction/total[target]-1),
              "interpretation": "Descriptive endpoint extrapolation in one deterministic history, using successive doublings of versions. It compares two laws of reception on that coordinate."},
        "per_version_series": series.name, "series_sha256": digest(series),
    }
    (destination/"central.json").write_text(json.dumps(result, indent=2, ensure_ascii=False)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("observations", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    observables(args.observations, args.output)
