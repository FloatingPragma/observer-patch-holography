"""Test relative arrival versions across nested arrays of native receivers."""

import argparse
import json
from pathlib import Path

import numpy as np

from ...openwave.row_28.clocked_waist_ambiguity import STOP, inventory, relay
from ...openwave.row_30.cross_level import RUNS, central_reads, enrolled_graph, level202_rows, require
from .native_wave_views import discriminate, relative


HERE = Path(__file__).resolve().parent
APERTURES = (1, 2, 4, 6)


def measure(material):
    folder = RUNS / "level202-r3000"
    manifest = json.loads((folder / "level202-central.json").read_text())
    home = int(manifest["observer_native_address"]) - int(manifest["key_offset_base"])
    require(STOP + max(APERTURES) < manifest["first_halo_version"], "Array reaches halo")
    archive = central_reads(folder / manifest["journal"], manifest, max_version=STOP)
    lookup = level202_rows(material, manifest)

    def row(owner):
        return lookup(np.uint64(owner))

    neighbors = enrolled_graph(row)
    home_dist = inventory(home, neighbors)
    require(home_dist == {s: hit[0] for s, hit in archive.items()}, "Wrong central radius census")
    # Fix the sources outside every array, with a full history in all receivers' windows.
    origins = sorted(s for s in archive if max(APERTURES) < home_dist[s] <= STOP-max(APERTURES))
    readers = sorted((s for s in archive if 0 < home_dist[s] <= max(APERTURES)),
                     key=lambda s: (home_dist[s], s))
    reads = {}
    for receiver in readers:
        arrivals, _, _, _ = relay(receiver, inventory(receiver, neighbors), row, neighbors, lambda i, j: 0)
        require(all(s in arrivals and arrivals[s][2] == archive[s][2] for s in origins),
                "Source identification or completeness failed")
        reads[receiver] = arrivals

    apertures = []
    for radius in APERTURES:
        stations = [s for s in readers if home_dist[s] <= radius]
        records = [{"origin": s, "versions": [archive[s][0]],
                    "peer_profile": relative([reads[receiver][s][0] for receiver in stations])}
                   for s in origins]
        tested = discriminate(records, lambda r: r["peer_profile"])
        sample = tested["example_of_maximum_alias"]
        if sample:
            sample = {"origin_offsets": [sample["near"]["origin"], sample["far"]["origin"]],
                      "central_versions": [sample["near"]["versions"][0], sample["far"]["versions"][0]],
                      "identical_relative_peer_versions": sample["profile"]}
        apertures.append({
            "radius_in_enrolled_hops": radius, "reader_offsets": stations,
            "distinct_relative_profiles": tested["distinct_profiles"],
            "sources_with_nonunique_range": tested["origins_with_nonunique_range"],
            "profile_only_in_sample_ceiling":
                tested["maximum_exact_in_sample_predictions_for_any_profile_only_rule"],
            "leave_one_source_out_exact_modal_predictions": tested["leave_one_origin_out_exact_modal_predictions"],
            "sources_without_matching_training_profile": tested["held_origins_without_a_matching_training_profile"],
            "example_of_largest_range_alias": sample,
        })
    return {
        "central_offset": home, "central_journal_sha256": manifest["journal_file_sha256"],
        "material_sha256": {k: manifest["inputs_sha256"][k] for k in
                            ("keys.u64", "rows.u8", "neighbors.u32", "core-mask.u8")},
        "common_source_offsets": origins, "central_range_interval": [max(APERTURES)+1, STOP-max(APERTURES)],
        "source_count": len(origins), "local_version_cutoff": STOP, "apertures": apertures,
        "scope": "The target is the archived central first-arrival version. Each feature contains only relative versions from noncentral receivers replayed on reciprocal records. Origin identities join the readings. The unknown additive offset is discarded for each source. No central time, measured angle, physical baseline or source load enters the feature. The ceiling is a finite in-sample discrimination bound and the leave-one-source-out score tests predictions.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("material", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    output = json.dumps(measure(args.material), indent=2) + "\n"
    if args.verify:
        require(output == (HERE / "wavefront-aperture.json").read_text(), "Different aperture result")
    else:
        print(output, end="")
