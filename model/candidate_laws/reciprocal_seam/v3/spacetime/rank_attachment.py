"""Match the three recorded Level 202 ingress mouths to the native slow Gram."""

import argparse
from collections import Counter
from itertools import combinations
import json
from math import acos, degrees, sqrt
from pathlib import Path

import numpy as np

from model.executable_model.carrier import CELL_SEAMS
from ...openwave.row_28.waist_test.heldout_geometry import clock_intervals
from ...openwave.row_30.cross_level import RUNS, central_reads, check_digest, enrolled_graph, level202_rows, require
from .tag_depth import measure as check_tag_replay


HERE = Path(__file__).resolve().parent
PORT_SHA = "5f07ac87c246cc62f26a0b125177d05d791979f4dbe4ed4598cd91efe39578a9"


def slow_gram():
    laplacian = 5 * np.eye(12)
    for i, j in CELL_SEAMS:
        laplacian[i, j] = laplacian[j, i] = -1
    energies, vectors = np.linalg.eigh(laplacian)
    selected = np.isclose(energies, 5 - sqrt(5))
    require(selected.sum() == 3, "Wrong slow-band multiplicity")
    return 4 * vectors[:, selected] @ vectors[:, selected].T


def measure(material):
    folder = RUNS / "level202-r3000"
    run = json.loads((folder / "level202-central.json").read_text())
    area_dir = HERE.parents[1] / "openwave/row_28"
    survey = json.loads((area_dir / "beacon_area/results.json").read_text())
    clock_run = json.loads((area_dir / "waist_test/results.json").read_text())["level202_certified_window"]
    tags = check_tag_replay()
    home = survey["receiver_offset"]
    require(survey["journal_sha256"] == run["journal_file_sha256"] == clock_run["input_digest"]
            and str(survey["receiver_native_address"]) == clock_run["center"] == run["observer_native_address"]
            and tags["tag_transcript_sha256"] == survey["matched_echo_transcript_sha256"],
            "Mismatched observers, clock or tag survey")
    observed = central_reads(folder / run["journal"], run, max_version=16)
    read_row = level202_rows(material, run)
    def row(owner):
        return read_row(np.uint64(owner))

    enrolled = enrolled_graph(row)
    check_digest(material / "ports.u8", PORT_SHA)
    keys = np.memmap(material / "keys.u64", dtype="<u8", mode="r")
    mouths = np.memmap(material / "ports.u8", dtype="u1", mode="r", shape=(len(keys), 3))

    def mouth_ids(owner):
        i = int(keys.searchsorted(np.uint64(owner)))
        require(int(keys[i]) == owner, "Unidentified observer")
        labels = list(map(int, mouths[i]))
        require(len(set(labels)) == 3 and max(labels) < 12, "Invalid native mouth labels")
        return labels

    gram = slow_gram()
    central_mouths = mouth_ids(home)
    local = gram[np.ix_(central_mouths, central_mouths)]
    cosine = -1 / sqrt(5)
    expected = np.eye(3) * (1-cosine) + cosine
    require(np.allclose(local, expected, atol=1e-12), "The native three-mouth Gram changed")
    normal_coefficient = sqrt((1+2*cosine)/3)

    # Actual local stock changes have a signed receipt at each end. Identify
    # the incoming mouth used for each change. The other nine mouths are not
    # external gateway slots. This calculation only counts strict primary writes.
    source_norms = Counter()
    versions_by_norm = {0: set(), 1: set()}
    verified_booked_mouths = 0
    zero_controls = {}
    central_word = None
    for owner, (version, ingress, load) in sorted(observed.items()):
        peers, record = row(owner)
        labels = mouth_ids(owner)
        word = np.zeros(12, dtype=int)
        require(load == int(record[0]), "Source preparation differs from central first receipt")
        for slot, peer in enrolled(owner).items():
            peer_neighbors, peer_row = row(peer)
            back = peer_neighbors.index(owner)
            own, other = int(record[4+slot]), int(peer_row[4+back])
            require(own >> 4 == other >> 4 and (own & 3) == ((other >> 2) & 3)
                    and (other & 3) == ((own >> 2) & 3), "Nonreciprocal sharp receipt")
            if own >> 4 == 1:
                require({own & 3, other & 3} == {0, 2}, "Strict write lacks one vacant and one double")
                word[labels[slot]] = 1 - (own & 3)
        require(sum(word) == int(record[1]) - load and np.count_nonzero(word) <= 1,
                "Signed writes differ from the settled home reading")
        norm = int(np.count_nonzero(word))
        require(abs(word @ gram @ word - norm) < 1e-12, "Native signed-write norm differs")
        if int(record[22]) == 1:
            slot = int(record[23])
            peer = peers[slot]
            back = row(peer)[0].index(owner)
            require((int(record[25]), int(record[26])) == (labels[slot], mouth_ids(peer)[back]),
                    "Booked source and arrival mouth disagree with calibrated labels")
            verified_booked_mouths += 1
        if owner == home:
            central_word = word.tolist()
            continue
        source_norms[norm] += 1
        versions_by_norm[norm].add(version)
        if norm == 0 and (load, ingress) == (1, 0):
            zero_controls.setdefault(version, owner)

    first_shell = survey["all_echo_shells"][0]
    nearest = set(first_shell["responder_offsets"])
    require(nearest == set(enrolled(home).values()) and first_shell["return_version"] == 2
            and all(observed[o][0] == 1 for o in nearest), "Nearest landmarks differ")
    ticks = clock_intervals(clock_run["added_local_clock_readout"])
    direct = ticks[first_shell["return_version"]]
    # A prompt static survey with equal radial distance r must have
    # T_direct=2r/c and T_transverse=(2r+r sqrt(2-2cos(theta)))/c.
    ratio = 1 + sqrt((1-cosine)/2)
    prediction = [ratio*t for t in direct]
    tours = survey["nearest_shell_three_leg_returns"]
    require({tuple(t["reflectors"]) for t in tours} == set(combinations(sorted(nearest), 2)),
            "Missing nearest landmark pair")
    versions = [t[direction] for t in tours for direction in ("forward", "reverse")]
    require(min(versions) == max(versions), "Nearest tours no longer share the same timestamp")
    held = ticks[versions[0]]
    require(held[0] > prediction[2], "Clock intervals do not resolve the prediction")
    return {
        "schema": "reciprocal-seam-v3.mouth-rank-attachment.v1", "observer_offset": home,
        "journal_sha256": run["journal_file_sha256"], "material_sha256": survey["material_sha256"],
        "native_mouth_table_sha256": PORT_SHA, "tag_transcript_sha256": tags["tag_transcript_sha256"],
        "central_ingress_mouth_ids": central_mouths, "native_slow_rank": 3,
        "normalized_three_mouth_gram": "diagonal 1; off-diagonal -1/sqrt(5)",
        "rank_on_zero_sum_three_mouth_words": 2,
        "signed_component_along_sum_of_mouth_rays": "sqrt((1-2/sqrt(5))/3) times the sum of the three coefficients",
        "coefficient": round(normal_coefficient, 9),
        "source_primary_write_survey": {
            "remote_origins": len(observed)-1, "strict_change_norm_and_counts": dict(sorted(source_norms.items())),
            "central_arrival_versions_by_source_norm": {k: sorted(v) for k, v in versions_by_norm.items()},
            "home_signed_primary_write_by_mouth": central_word,
            "same_quiet_source_word_single_load_slot_zero_example": [
                {"source_offset": zero_controls[v], "central_arrival_version": v}
                for v in (min(zero_controls), max(zero_controls))],
            "booked_source_and_receiver_mouth_pairs_crosschecked": verified_booked_mouths,
        },
        "nearest_landmark_test": {
            "landmarks_by_native_slot": run["supplier_offsets_by_native_slot"],
            "native_between_mouth_angle_degrees": round(degrees(acos(cosine)), 6),
            "observed_direct_pulses_lower_estimate_upper": [round(x, 5) for x in direct],
            "predicted_transverse_over_direct": round(ratio, 9),
            "predicted_transverse_pulses_lower_estimate_upper": [round(x, 5) for x in prediction],
            "held_transverse_pulses_lower_estimate_upper": [round(x, 5) for x in held],
            "held_directions_disjoint_from_predicted_interval": len(versions),
            "distinct_held_clock_timestamps": len(set(versions)),
            "conditional_simultaneous_clock_coverage": 0.99,
        },
        "scope": "Sharp primary stock changes, slot identities and first-origin versions are native records. The slow Gram is the independently specified cell response metric. Treating its mouth rays as sky bearings and the added tag tours as prompt optical ranges on stationary locally Euclidean paths fails on these nearest landmarks. This does not exclude a different effective-frame observable, service delays, or additional propagation dynamics. No physical distance is inferred from the source-write census.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("material", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = json.dumps(measure(args.material), indent=2) + "\n"
    if args.verify:
        require(result == (HERE / "rank-attachment.json").read_text(), "Different attachment receipt")
    else:
        print(result, end="")
