"""Fit footprint relations on the Level 13 patch and test once on the Level 202 catalogue."""
import argparse
from collections import Counter, defaultdict
from csv import DictReader
import gzip
import json
from math import log
from pathlib import Path

from .catalogue import sha256


HERE = Path(__file__).resolve().parent
RESULT = HERE / "cross-level.json"
PRIOR = 8  # number of training observations for shrinkage to the coarser rule


def read_board(path):
    groups = defaultdict(Counter)
    examples = {}
    with gzip.open(path, "rt", newline="") as stream:
        for r in DictReader(stream):
            n, w, plus = (int(r[k]) for k in ("edges", "bond_work_half_gaps", "positive_marked_seams"))
            h = -float(r["ordered_seam_load_entropy_change_nats"])
            g = (n, r["shape"], w)
            cell = groups[g]
            cell["N"] += 1
            cell["H"] += h
            cell["HH"] += h*h
            cell["lower"] += int(r["lower_z"])
            cell["upper"] += int(r["upper_z"])
            # Keep one measured ID per entropy and work in each shape and size.
            examples.setdefault((n, r["shape"], w, min(plus,n-plus)), (int(r["component_id"]), h))
    return groups, examples


def fit(cells):
    global_counts = Counter()
    coarse = defaultdict(Counter)
    for group, counts in cells.items():
        global_counts.update(counts)
        coarse[group[:2]].update(counts)
    global_mean = global_counts["H"] / global_counts["N"]
    global_sign = (global_counts["lower"]+0.5)/(global_counts["lower"]+global_counts["upper"]+1)

    def estimate(group):
        mean, sign = global_mean, global_sign
        results = []
        for tier in (coarse.get(group[:2], {}), cells.get(group, {})):
            total = tier.get("N", 0)
            mean = (tier.get("H", 0) + PRIOR*mean) / (total+PRIOR)
            lo, hi = tier.get("lower", 0), tier.get("upper", 0)
            sign = (lo + PRIOR*sign) / (lo+hi+PRIOR)
            results.append((mean, sign))
        return results
    return estimate


def test(train, held, min_edges):
    estimates = fit(train)
    n = signed = seen = 0
    square_losses, log_scores = [0., 0.], [0., 0.]
    for group, cell in held.items():
        if group[0] < min_edges:
            continue
        n += cell["N"]
        signed += cell["lower"] + cell["upper"]
        if group in train:
            seen += cell["N"]
        for i, (mean, p) in enumerate(estimates(group)):
            square_losses[i] += cell["HH"] - 2*mean*cell["H"] + cell["N"]*mean*mean
            log_scores[i] += cell["lower"]*log(p) + cell["upper"]*log(1-p)
    return {"test_footprints": n, "test_signed_deliveries": signed, "footprints_in_seen_work_bins": seen,
            "entropy_MSE_size_shape_then_with_bond_work": [s/n for s in square_losses],
            "signed_log_scores_size_shape_then_with_bond_work": log_scores,
            "signed_log_score_gain_from_work_nats": log_scores[1]-log_scores[0]}


def witnesses(examples):
    by_work, by_orientation = {}, {}
    same_work = same_entropy = None
    for (n, shape, w, minority), (key, h) in sorted(examples.items()):
        if n < 2:
            continue
        entry = {"component_id": key, "edges": n, "shape": shape, "bond_work_half_gaps": w,
                 "minority_orientation_seams": minority, "ordered_entropy_change_nats": -h}
        gw, gh = (n, shape, w), (n, shape, minority)
        if same_work is None and gw in by_work and by_work[gw]["minority_orientation_seams"] != minority:
            same_work = [by_work[gw], entry]
        if same_entropy is None and gh in by_orientation and by_orientation[gh]["bond_work_half_gaps"] != w:
            same_entropy = [by_orientation[gh], entry]
        by_work[gw] = entry
        by_orientation[gh] = entry
    return {"same_size_shape_work_different_entropy": same_work,
            "same_size_shape_entropy_different_work": same_entropy}


def delivered_sign(summaries):
    tables = [json.loads(p.read_text())["receipt_work_by_sign"]["lower_upper_counts_by_repair_gain_half_gaps"]
              for p in summaries]
    train, test_counts = tables
    # Jeffreys half-count per sign keeps a prediction defined even for an empty training bin.
    lower = sum(a for a,b in train.values())
    all_signs = sum(a+b for a,b in train.values())
    pooled = (lower+0.5)/(all_signs+1)
    gain = 0.0
    for w,(a,b) in test_counts.items():
        lo,hi = train[w]
        p = (lo+0.5)/(lo+hi+1)
        gain += a*log(p/pooled) + b*log((1-p)/(1-pooled))
    return {"source_summary_sha256": [sha256(p) for p in summaries], "train_then_test_sign_tables": tables,
            "training_deliveries": all_signs, "test_deliveries": sum(a+b for a,b in test_counts.values()),
            "gain_over_pooled_log_score_nats": gain,
            "unit": "One archived weak-Z sign matched to its own formation edge. Both the per-work-bin and pooled "
                    "predictions use a half-count per sign, and only Level 13 trains their probabilities."}


def run():
    paths = {b: HERE / f"{b}-work-entropy.csv.gz" for b in ("l13", "l202")}
    train, ex13 = read_board(paths["l13"])
    held, ex202 = read_board(paths["l202"])
    return {"train": "l13", "test": "l202", "files_sha256": {b: sha256(p) for b,p in paths.items()},
            "design": "Predict the magnitude of the ordered sharp seam entropy change once per footprint, "
                      "and the sign once per linked weak-Z delivery. Fit by size and shape, then add "
                      "total bond work in half-gaps. Both tiers use eight training observations of "
                      "shrinkage to the parent, falling back to its prediction for an unseen cell.",
            "all": test(train, held, 1), "multiple_marked_seams": test(train, held, 2),
            "named_formation_sign_prediction": delivered_sign([HERE / "l13-summary.json", HERE / "l202-work-entropy.json"]),
            "finite_witnesses": {"l13": witnesses(ex13), "l202": witnesses(ex202)},
            "scope": "Fixed census and native seeds. The fits compare recorded detector distributions. "
                     "No independent-footprint sampling model, vacuum energy or uncertainty on a "
                     "universal cross-level law is assumed."}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    serial = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    if cli.parse_args().verify:
        if serial != RESULT.read_text():
            raise SystemExit("Archived footprint comparison differs")
        print("Verified held-out predictions and individual counterexamples on both boards.")
    else:
        RESULT.write_text(serial)
