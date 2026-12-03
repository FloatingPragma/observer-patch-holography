"""Trace the primary records behind observer 13's later seam measurement.

Run from RER with python -B -m model.candidate_laws.reciprocal_seam_history.experiments.neutral_current.settlement_path
and --output FILE. The optional --table PATH reuses the published acquisition table.
"""
import argparse
from collections import Counter
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from ....reciprocal_seam.experiments.neutral_current.native_preparation import NativePreparation, TABLE_HASH, build_table
from ....reciprocal_seam_history.experiments.phase_arrival.replay import graph_distances


def orientations(runner, overrides=None):
    settings = {} if overrides is None else overrides.copy()
    pair = []
    for left, right in ((2, 0), (0, 2)):
        settings[8], settings[20] = (left, -1, -1, -1), (right, -1, -1, -1)
        pair.append(runner.run(settings))
    return pair


def source_chain(runner, plus, minus):
    ballots = [int.from_bytes(r[14:22].tobytes(), "little") for r in plus]
    changed = []
    for a, neighbours in enumerate(runner.graph):
        for slot, peer in enumerate(neighbours):
            b = int(peer)
            if b <= a:
                continue
            back = int(runner.reverse[a, slot])
            records = []
            for arm in (plus, minus):
                ab, ba = int(arm[a, 4 + slot]), int(arm[b, 4 + back])
                material = [ab & 3, (ab >> 2) & 3]
                if material[::-1] != [ba & 3, (ba >> 2) & 3] or ab >> 4 != ba >> 4:
                    raise ValueError("Endpoints disagree about the repair")
                records.append({"loads_before_offer": material, "public_decision": ab >> 4})
            if records[0]["public_decision"] != records[1]["public_decision"]:
                priority = sorted((ballots[a], ballots[b]), reverse=True)
                changed.append((priority, {"seam": [a, b], "forward": records[0], "reversed": records[1]}))
    return [record for _, record in sorted(changed, key=lambda item: item[0], reverse=True)]


def resident_and_partner(rows, graph):
    row = rows[13]
    partner = int(graph[13, row[3]]) if row[2] == 2 else None
    return (int(row[1]), partner)


def experiment(runner):
    plus, minus = orientations(runner)
    chain = source_chain(runner, plus, minus)
    local = [resident_and_partner(arm, runner.graph) for arm in (plus, minus)]
    patch = {owner for event in chain for owner in event["seam"]}
    if patch != {8, 20, 11, 10, 13} or local != [(1, 10), (0, None)]:
        raise ValueError("This replay does not match the registered source and receiver")
    homes = plus[:, 0]
    if homes[11] != 0:
        raise ValueError("The intermediate site must start vacant")
    # Select distant controls from geometry and initial loads alone.
    nearest = np.min([graph_distances(runner.graph, site) for site in patch], axis=0)
    donors = np.flatnonzero((nearest >= 4) & (homes == 1))
    far_empty = np.flatnonzero((nearest >= 4) & (homes == 0))
    if not len(donors) or not len(far_empty):
        raise ValueError("No balanced preparation control available")
    sham = int(far_empty[np.argmax(nearest[far_empty])])
    histogram = np.bincount(homes, minlength=3)
    panels = []
    for fill in (11, sham):
        outcomes = Counter()
        for donor in donors:
            overrides = {fill: (1, -1, -1, -1), int(donor): (0, -1, -1, -1)}
            arms = orientations(runner, overrides)
            for arm in arms:
                if not np.array_equal(np.bincount(arm[:, 0], minlength=3), histogram):
                    raise ValueError("The load histogram changed")
                if not np.array_equal(arm[:, 7:22], plus[:, 7:22]):
                    raise ValueError("The enrollments, service depths or ballots changed")
            outcomes[tuple(resident_and_partner(arm, runner.graph) for arm in arms)] += 1
        panels.append({
            "vacancy_filled": fill, "distance_from_chain": int(nearest[fill]),
            "outcomes_at_13": [{"forward_load_and_partner": positive,
                                "reversed_load_and_partner": negative, "donors": count}
                               for (positive, negative), count in outcomes.items()],
        })
    return {
        "release": "20261201-coupled-v2", "owners": len(runner.graph), "seed": runner.seed,
        "untreated_rows_sha256": runner.untreated_hash, "tables_sha256": TABLE_HASH,
        "source": [8, 20], "receiver": 13, "baseline_forward_and_reversed_load_partner": local,
        "changed_primary_decisions": chain,
        "ordering": "One legal service order from the sealed ballots. Each pair of entries uses the loads reconstructed at both endpoints and their agreed strict (1) or quiet (0) decision. The order is not an observer clock.",
        "donors": len(donors), "original_load_histogram": histogram.tolist(),
        "control": "Move one originally single home into an originally vacant home before enrollment, leaving the donor vacant. Repeat both source orientations for every originally single donor four or more gateways from the four-seam chain. The comparison fills 11 or the most distant originally vacant home (lowest address breaks ties).",
        "panels": panels,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--table", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    with TemporaryDirectory(prefix="reciprocal-primary-path-") as folder:
        scratch = Path(folder)
        result = experiment(NativePreparation(scratch, args.table or build_table(scratch)))
    args.output.write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
