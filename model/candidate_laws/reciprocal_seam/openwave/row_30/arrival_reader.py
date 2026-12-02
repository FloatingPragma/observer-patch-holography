"""Forward-test the first-detection reader on two discrete Klein–Gordon fields."""

import argparse
import json
from pathlib import Path

from cross_level import RUNS, central_reads, enrolled_graph, level13_rows, level202_rows


HERE = Path(__file__).resolve().parent
WINDOW = 24


def observed_disk(row, journal_path, receipt):
    """Build a causal disk from reciprocal contacts and compare it with one observer's journal."""
    center = int(receipt["observer_native_address"]) - int(receipt["key_offset_base"])
    observed = central_reads(journal_path, receipt, max_version=WINDOW)
    if observed.get(center, (None,))[0] != 0:
        raise ValueError("Missing initial receiver record")
    neighbors = enrolled_graph(row)
    edges = {}
    frontier = {center}
    for _ in range(WINDOW + 1):
        next_frontier = set()
        for owner in frontier:
            peers = tuple(neighbors(owner).values())
            edges[owner] = peers
            next_frontier.update(peers)
        frontier = next_frontier.difference(edges)
    for owner, (_, _, reading) in observed.items():
        if int(row(owner)[1][0]) != reading:
            raise ValueError("The journal payload differs from its preparation")
    return center, edges, {owner: record[0] for owner, record in observed.items()}


def forward_response(center, edges, observed, mass_coefficient):
    # Integers represent 4**n times the amplitude at n. The spatial coefficient is
    # 1/4 and the mass-squared coefficient is mass_coefficient/4. The initial
    # conditions are one unit impulse at n=0 and zero at n=-1.
    previous = dict.fromkeys(edges, 0)
    field = previous.copy()
    field[center] = 1
    ideal, thresholded = {}, {}
    central_trace = []
    for n in range(WINDOW + 1):
        denominator = 4**n
        for owner, value in field.items():
            if value:
                ideal.setdefault(owner, n)
            if abs(value) * 256 >= denominator:
                thresholded.setdefault(owner, n)
        if n <= 2:
            central_trace.append([field[center], denominator])
        if n < WINDOW:
            nxt = {}
            for owner, peers in edges.items():
                laplacian = sum(field.get(peer, 0) for peer in peers) - len(peers)*field[owner]
                nxt[owner] = (8-mass_coefficient)*field[owner] + laplacian - 16*previous[owner]
            previous, field = field, nxt

    matches = sum(ideal.get(owner) == t for owner, t in observed.items())
    return {
        "mass_squared_coefficient": ("1/4" if mass_coefficient else "0"),
        "ideal_first_detection_matches": matches,
        "ideal_extra_origins": len(ideal.keys() - observed.keys()),
        "ideal_matches_after_version_two": sum(t > 2 and ideal.get(o) == t for o,t in observed.items()),
        "finite_threshold_first_detection_matches": sum(thresholded.get(o) == t for o,t in observed.items()),
        "amplitude_at_center_numerator_and_denominator_versions_0_1_2": central_trace,
    }


def run(row, journal_path, certificate):
    center, edges, observed = observed_disk(row, journal_path, certificate)
    responses = [forward_response(center, edges, observed, mass) for mass in (0, 1)]
    if any(r["ideal_first_detection_matches"] != len(observed) or r["ideal_extra_origins"] for r in responses):
        raise ValueError("Proposed first-detection reader disagrees with the observed journal")
    return {"release": certificate["release"], "level": certificate["level"],
            "journal_sha256": certificate["journal_file_sha256"], "local_versions": [0, WINDOW],
            "observed_origins": len(observed), "origins_after_version_two": sum(t > 2 for t in observed.values()),
            "spatial_coefficient": "1/4", "finite_threshold_relative_to_unit_launch": "1/256",
            "interpretation": "Comparison fields driven by a unit impulse on the enrolled graph. "
                              "The measured targets are source identity and first receipt version. "
                              "The fields' signed amplitudes and mass coefficients are control inputs.",
            "response": responses}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--level13-shards", type=Path, required=True)
    parser.add_argument("--level13-manifest", type=Path, required=True)
    parser.add_argument("--level13-journal", type=Path, required=True)
    parser.add_argument("--level202-material", type=Path, required=True)
    parser.add_argument("--runs", type=Path, default=RUNS)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    r13 = json.loads((args.runs / "level13-observer0.json").read_text())
    r202_dir = args.runs / "level202-r3000"
    r202 = json.loads((r202_dir / "level202-central.json").read_text())
    small, _ = level13_rows(args.level13_shards, args.level13_manifest,
                            args.runs / "level13-material-identity.json")
    large = level202_rows(args.level202_material, r202)
    result = {"level13": run(small, args.level13_journal, r13),
              "level202": run(large, r202_dir / r202["journal"], r202)}
    if args.verify:
        if result != json.loads((HERE / "arrival-reader.json").read_text()):
            raise ValueError("First-detection control differs from the archived result")
    else:
        print(json.dumps(result, indent=2))
