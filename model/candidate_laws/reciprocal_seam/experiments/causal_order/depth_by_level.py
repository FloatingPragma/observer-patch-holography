"""Bounds for the primary observer records of Reciprocal Seam 20261201-coupled-v2.

Run directly with sphere levels as arguments. --exchangeable-ballots adds a
separate probability bound for ordered comparisons under uniformly ranked
owner ballots. The primary material bound requires no ballot distribution.


Historical replay of the registered December 1 preparation. Its material detector and archive identifiers belong to that acquisition.
"""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
from math import factorial
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
if not __package__:
    sys.path.insert(0, str(HERE.parents[4]))
from model.candidate_laws.reciprocal_seam_history.source import verified_blob
KERNEL_SHA = "c2751a6c879fdcdd7e0c413db530b22a21475b14330233f9d540716eaeb470b1"


def succession_tail(owners):
    """Upper one-percent tail under a uniform permutation of owner ranks."""
    for distinct_owners in range(2, owners + 2):
        k = distinct_owners
        # A descending path of k distinct owners in the square of the
        # trivalent gateway graph has at most 9 choices, then at most 8.
        paths = owners * 9 * 8**(k - 2)
        probability = Fraction(paths, factorial(k)) if k <= owners else Fraction(0)
        if probability <= Fraction(1, 100):
            ceiling = 3 * (k - 1)
            all_seams = 3 * owners // 2
            return {
                "seam_events_ceiling_at_99_percent": min(ceiling, all_seams),
                "strict_exceedance_probability_upper": float(probability) if ceiling < all_seams else 0,
                "decreasing_owner_path_threshold": k,
            }


def sphere(level, exchangeable_ballots=False):
    if level < 0:
        raise ValueError("Level must be a nonnegative integer")
    owners = 20 * 4**level
    seams = 3 * owners // 2
    result = {
        "level": level,
        "owners": str(owners),
        "primary_events": str(owners + seams),
        "material_depth_upper_edges": 2,
        "maximum_closed_primary_interval_upper_events": 3,
        "primary_comparable_pairs_lower": str(2 * seams),
        "primary_comparable_pairs_upper": str(7 * owners),
        "primary_comparisons_per_observer": 3,
    }
    if exchangeable_ballots:
        result["exchangeable_ballot_succession"] = succession_tail(owners)
    return result


def check_measured_orders():
    if sha256(verified_blob("coupled_run.cpp")).hexdigest() != KERNEL_SHA:
        raise ValueError("Reaudit the bounds against the changed kernel")
    pilot = json.loads((HERE / "audit.json").read_text())
    if pilot["kernel_sha256"] != KERNEL_SHA:
        raise ValueError("Pilot was measured on a different kernel")
    for arm in pilot["arms"].values():
        reads = arm["order_free_writer_reconstruction"]["material_from_unique_strict_receipt"]
        seams = sum(arm["decisions"].values())
        order = arm["read_from"]
        if (order["strict_ordered_pairs"] != 2 * seams + 2 * reads
                or order["maximum_height_in_edges"] != (2 if reads else 1)):
            raise ValueError("Pair count or height disagrees with the explicit pilot order")
    measured = json.loads((HERE / "level202_primary_results.json").read_text())
    counts, order = measured["all_buffered"], measured["full_buffered_primary_order"]
    reads = counts["endpoint_reads_from_strict_writers"]
    if (reads > 4 * counts["strict"]
            or 2 * counts["strict"] > measured["buffered_owners"]
            or order["strict_ordered_pairs"] != 2 * counts["shared_opportunities"] + 2 * reads
            or order["maximum_material_enrollment_height"] != 2
            or order["maximum_closed_interval_events"] != 3):
        raise ValueError("Height or branching differs from the large-slice census")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("levels", nargs="*", type=int, default=[0, 2, 8, 13, 202])
    parser.add_argument("--exchangeable-ballots", action="store_true")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if any(level < 0 for level in args.levels):
        parser.error("Levels must be nonnegative")
    check_measured_orders()
    result = {
        "release": "20261201-coupled-v2",
        "kernel_sha256": KERNEL_SHA,
        "domain": "One sealed primary batch on the full trivalent sphere. One preparation per owner, one joint opportunity per seam. The depth unit is a certified writer-to-consumer link.",
        "pair_identity": "If E is the number of seams and R the number of endpoint reads of an earlier strict write, there are exactly 2E + 2R strictly comparable pairs.",
        "terminal_scope": "The independently booked finite terminal comparisons have no recursively consumed terminal output in this release.",
        "full_sphere_scope": "The bounds apply to the mathematical local rule at each level. The measured Level 202 run covers a buffered slice. Its fully interior height-two witness attains the bound in any completion preserving those receipts.",
        "spheres": [sphere(level, args.exchangeable_ballots) for level in args.levels],
    }
    if args.exchangeable_ballots:
        result["succession_assumption"] = "Additional uniform random permutation of all owner ranks. A chain switches endpoints at shared seams. The numerical probability concerns succession of enrolled comparisons only. The registered seeded 64-bit ballot generator does not establish this full-sphere permutation law."
    payload = json.dumps(result, indent=2) + "\n"
    if args.output:
        args.output.write_text(payload)
    else:
        print(payload, end="")


if __name__ == "__main__":
    main()
