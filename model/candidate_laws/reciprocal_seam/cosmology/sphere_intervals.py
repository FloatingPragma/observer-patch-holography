"""Recheck finite read-from intervals against the complete electric-release sphere journals."""

import argparse
from fractions import Fraction
import json
from math import comb, log
from pathlib import Path

import numpy as np

from .. import RELEASE
from ..spacetime.intervals import audit
from .central import checked, digest, require

HERE = Path(__file__).resolve().parent


def replay(archive):
    catalogue = json.loads((archive / "catalogue.json").read_text())
    pins = json.loads((HERE / "provenance.json").read_text())
    require(catalogue["release"] == pins["release"] == RELEASE, "Wrong electric release")
    results = []
    for level in (1, 2, 3, 4):
        name = f"level{level}"
        entry = catalogue["runs"][name]
        path = archive / entry["manifest"]
        run = json.loads(path.read_text())
        require(digest(path) == entry["manifest_sha256"] == pins["runs"][name]["manifest_sha256"]
                and run["run"] == name and run["release"] == RELEASE
                and run["closure_certified"] and run["electric_kernel_sha256"] == pins["electric_kernel_sha256"],
                "Complete sphere preparation differs from the verified electric release")
        journal = checked(archive, run, run["journal"])
        result = audit({"level": level, "archive": journal, "archive_sha256": run["files"][run["journal"]]["sha256"]})
        result["manifest_sha256"] = entry["manifest_sha256"]
        previous = None
        for interval in result["intervals"]:
            n = interval["interior_events"]
            # Endpoints are comparable to each other and to every interior event.
            interior_pairs = interval["strict_comparable_pairs"] - 2 * n - 1
            interval["strict_interior_comparability"] = str(Fraction(interior_pairs, comb(n, 2)))
            if previous:
                interval["open_count_exponent_from_previous_doubling"] = log(n / previous, 2)
            previous = n
        with np.load(journal, allow_pickle=False) as bundle:
            receipts = bundle["first_receipts"]
            peers = np.flatnonzero((receipts[0] >> 4) == 1)
            require(len(peers) == 3, "The centre does not have the registered three-way neighbourhood")
            stations = [0, *map(int, peers)]
            distances = receipts[np.ix_(stations, stations)] >> 4
            expected = np.array([[0, 1, 1, 1], [1, 0, 2, 2], [1, 2, 0, 2], [1, 2, 2, 0]])
            require(np.array_equal(distances, expected), "Four-observer hop-control readings differ")
            witness = np.array([-3, 1, 1, 1])
            invalid = int(witness @ distances.astype(np.int64)**2 @ witness)
            require(invalid > 0, "Hop distances did not exclude a Euclidean ruler")
            result["measured_first_arrival_hop_ruler_control"] = {
                "stations": stations, "first_arrival_versions_receiver_rows": distances.tolist(),
                "zero_sum_weights": witness.tolist(), "quadratic_form_in_squared_distances": invalid,
            }
        results.append(result)
    return {
        "release": RELEASE, "runs": results,
        "event_rule": "Retain each local preceding snapshot and every preceding peer snapshot "
                      "whose load arrived here for the first time. Authenticate the supplying tag and load at both ends.",
        "euclidean_ruler_test": "If D_ij is the Euclidean distance, then for any sum-zero weights "
                               "w, sum_i,j w_i w_j D_ij^2 = -2 |sum_i w_i x_i|^2 <= 0. "
                               "A positive value excludes an exact Euclidean distance per enrolled hop.",
        "dimension_reference_strict_interior": {"2+1": "8/35", "3+1": "1/10",
                                                 "domain": "Uniform flat Lorentzian causal diamonds"},
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--output", type=Path, default=HERE / "sphere-intervals.json")
    args = parser.parse_args()
    args.output.write_text(json.dumps(replay(args.archive.resolve()), indent=2, allow_nan=False) + "\n")
