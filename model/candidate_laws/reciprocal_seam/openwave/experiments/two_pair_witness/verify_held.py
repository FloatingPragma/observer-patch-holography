"""Audit the deposited held comparison and bind trial scoring to its record count."""
import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from verify import (
    HERE, REPLAY_TOL, check_source, count_score, digest, export, freeze_commit,
    join_trials, require, verify_receipt,
)

# Allow floating-library variation in a maximum of differences between near-equal tables.
DIFFERENCE_ATOL = 1e-12
HELD_CASES = {"prediction": False, "mutual_phase_off": True}


def check_difference(label, deposited, replayed):
    require(
        all(type(x) in (float, int) and 0 <= x < REPLAY_TOL for x in (deposited, replayed)),
        f"{label}: invalid pointer_max_difference",
    )
    require(abs(deposited - replayed) <= DIFFERENCE_ATOL,
            f"{label}: pointer_max_difference differs from the two-method replay")


def verify_held(root, receipt, protocol, protocol_sha, freeze):
    from study import Cohort, Gaussian, compare

    held = receipt["held"]
    if held["cohort"]["eligible"]:
        for label in HELD_CASES:
            value = held[label]["pointer_max_difference"]
            require(type(value) in (float, int) and 0 <= value < REPLAY_TOL,
                    f"{label}: invalid pointer_max_difference")

    verdict = verify_receipt(root, receipt, protocol, protocol_sha, freeze)
    if not held["cohort"]["eligible"]:
        return verdict

    with TemporaryDirectory(prefix="oph-two-pair-difference-") as tmp:
        data = Path(tmp)
        export(root, data, [4])
        path = data / "pairs_L4.json"
        require(digest(path) == held["export_sha256"], "held export digest for difference replay")
        cohort = Cohort(root, path, 4)
        _, (_, i, j) = cohort.choose()
        n = min(cohort.tips[i], cohort.tips[j])
        gaussian = Gaussian(cohort)
        for label, suppress in HELD_CASES.items():
            replayed, _ = compare(cohort, gaussian, i, j, n, protocol, suppress=suppress)
            check_difference(label, held[label]["pointer_max_difference"],
                             replayed["pointer_max_difference"])
    return verdict


def score_held_trials(protocol, trials, protocol_sha, expected_d):
    require(type(trials["D"]) is int and trials["D"] == expected_d,
            f"held comparison requires D={expected_d}; submitted D={trials['D']!r}")
    # Once D is bound to the verified receipt, the frozen join also requires
    # both owners' record counts to match it on every attempted trial.
    banks = join_trials(protocol, trials, protocol_sha)
    return {"level": 4, "D": expected_d} | count_score(protocol, banks, protocol_sha)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ldc-root", required=True, type=Path)
    parser.add_argument("--receipt", required=True, type=Path)
    parser.add_argument("--score-trials", type=Path)
    args = parser.parse_args()
    protocol_path = HERE / "protocol.json"
    try:
        protocol = json.loads(protocol_path.read_bytes())
        protocol_sha = digest(protocol_path)
        check_source(args.ldc_root, protocol)
        receipt = json.loads(args.receipt.read_bytes())
        verdict = verify_held(args.ldc_root, receipt, protocol, protocol_sha, freeze_commit(protocol_path))
        if args.score_trials is None:
            print(verdict)
            return
        cohort = receipt["held"]["cohort"]
        require(cohort["eligible"] > 0, "no eligible held comparison for trial scoring")
        trials = json.loads(args.score_trials.read_bytes())
        print(json.dumps(score_held_trials(protocol, trials, protocol_sha, cohort["D"]), indent=2))
    except (ValueError, KeyError, TypeError) as error:
        parser.exit(1, f"held verification failed: {error}\n")


if __name__ == "__main__":
    main()
