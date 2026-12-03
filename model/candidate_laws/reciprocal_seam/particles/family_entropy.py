"""Compare common receiver alphabets across recorded footprints and declared cyclic modes."""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
from hashlib import sha256
from itertools import combinations
import json
from math import log
from pathlib import Path

import numpy as np

from model.experiments.joined_seam.replay import WEAK_DOWN
from ..openwave.row_04.free_meter import effects

HERE = Path(__file__).resolve().parent
RER = HERE.parents[3]
ATLAS = RER.parent / "experiment-atlas/data/reciprocal-seam-v3"
IE = RER / "model/experiments/interval_echo_lepton_register/results.json"
OUTPUT = HERE / "family-entropy.json"
SHAPES = ("dipole", "balanced_path", "interior_mark_path", "branch", "cycle")
GROUPS = ("no_third_receipt", "other_axes_only", "lower_only", "upper_only", "both_Z")
EXAMPLES = {"l13": (1719147, 18110, 7796), "l202": (4391485517, 4290841757, 4290827250)}


def distribution(counts):
    total = sum(counts)
    if total <= 0:
        raise ValueError("No observed outcome on this alphabet")
    return [n / total for n in counts]


def kl(p, q):
    if any(x > 0 and y == 0 for x, y in zip(p, q, strict=True)):
        return "infinity"
    return sum(x * log(x / y) for x, y in zip(p, q, strict=True) if x)


def contrasts(a, b):
    p, q = distribution(a), distribution(b)
    middle = [(x + y) / 2 for x, y in zip(p, q, strict=True)]
    return {"KL_A_to_B": kl(p,q), "KL_B_to_A": kl(q,p),
            "JS_equal_prior": (kl(p,middle) + kl(q,middle)) / 2,
            "total_variation": sum(abs(x-y) for x,y in zip(p,q,strict=True))/2}


def pairs(counts):
    return {a + "__" + b: contrasts(counts[a], counts[b]) for a,b in combinations(counts,2)}


def read_board(path, level):
    families = defaultdict(Counter)
    signed = defaultdict(Counter)
    two_edge = defaultdict(Counter)
    exemplars = {}
    with gzip.open(path, "rt", newline="") as stream:
        reader = csv.DictReader(stream)
        if reader.fieldnames != ["component_id","shape_index","edges","third_receipts","lower_z","upper_z"]:
            raise ValueError("Footprint census schema changed")
        ids = set()
        for row in reader:
            key, shape, edges, receipts, lower, upper = map(int,row.values())
            if key in ids or min(lower,upper) < 0 or lower+upper > receipts or edges < 1:
                raise ValueError("Invalid footprint or receipt")
            ids.add(key)
            name = SHAPES[shape]
            group = ("both_Z" if lower and upper else "lower_only" if lower else "upper_only" if upper
                     else "other_axes_only" if receipts else "no_third_receipt")
            families[name][group] += 1
            signed[name].update({"lower":lower, "upper":upper})
            if edges == 2:
                two_edge[name].update({"lower":lower, "upper":upper})
            if key in EXAMPLES[level]:
                if EXAMPLES[level].index(key) != shape or (lower,upper) != (1,0):
                    raise ValueError("Selected charged-footprint reading changed")
                exemplars[name] = key
    names = [shape for shape in SHAPES if shape in families]
    words = {name:[families[name][outcome] for outcome in GROUPS] for name in names}
    z = {name:[signed[name][side] for side in ("lower","upper")] for name in names}
    fixed = {name:[two_edge[name][side] for side in ("lower","upper")] for name in
             ("balanced_path","interior_mark_path")}
    if len(exemplars) != 3 or sum(map(sum,words.values())) != {"l13":39823,"l202":528330}[level]:
        raise ValueError("Incomplete authenticated board")
    return {"file_sha256": sha256(path.read_bytes()).hexdigest(),
            "selected_charge_compatible_component_ids": exemplars,
            "footprint_observation_counts": words, "signed_receipt_counts": z,
            "footprint_observation_comparisons": pairs(words), "signed_receipt_comparisons": pairs(z),
            "two_edge_signed_counts": fixed, "two_edge_signed_comparison": pairs(fixed)}


def heldout(training, test):
    """Freeze sign rates on L13, using only the three classes with both signs on both levels."""
    names = SHAPES[:3]
    train = training["signed_receipt_counts"]
    pooled = distribution([sum(train[n][i] for n in names) for i in (0,1)])
    gains = {}
    for name in names:
        prob = distribution(train[name])
        gains[name] = sum(k*log(p/q) for k,p,q in zip(test["signed_receipt_counts"][name],prob,pooled,strict=True))
    n = sum(sum(test["signed_receipt_counts"][name]) for name in names)
    return {"training":"l13", "test":"l202", "classes": names, "test_signs":n,
            "shape_minus_pooled_log_score_nats":sum(gains.values()), "contribution_by_shape":gains,
            "gain_per_test_reading_nats":sum(gains.values())/n}


def interval_echo(path):
    archive = json.loads(path.read_text())
    modes = archive["character_ports"]
    if modes != [0,7,5] or archive["carrier_cells"] != 20 or archive["charge_relative_to_filled_host"] != -1:
        raise ValueError("Different three-line preparation")
    samples = {}
    for entry in archive["release"]["records"]:
        counts = entry["home_and_no_vacancy_counts"]
        if any(len(row) != 13 or sum(row) != archive["shots_per_bank"] for row in counts):
            raise ValueError("Unbalanced return histogram")
        full = {str(mode):row for mode,row in zip(modes,counts,strict=True)}
        returned = {mode: [sum(row[i] for i in modes), sum(row)-sum(row[i] for i in modes)]
                    for mode,row in full.items()}
        samples[str(entry["time"])] = {"raw_13_bin_counts":full, "full_detector":pairs(full),
                                       "character_return_or_else_counts":returned,
                                       "return_or_else":pairs(returned)}
    return {"file_sha256":sha256(path.read_bytes()).hexdigest(), "law":"Interval Echo",
            "preparation":"Three distinct reader outputs reversed and independently released on one filled host",
            "initial_mode_ports":modes, "records":samples}


def lower_code_register():
    """A successful ideal signed Z read has a one-dimensional range on the registered stocks."""
    projector = list(effects())[2][0]
    basis = np.eye(len(projector))[:, WEAK_DOWN]
    if not np.array_equal(projector, np.outer(basis, basis)):
        raise ValueError("Registered lower release is no longer rank one")
    # P rho P / tr(P rho) equals P for every density with a successful herald.
    # A tensor factor carrying an unobserved family label would survive outside this register.
    return {"register":"One local stock, after the aligned lower-Z projection",
            "projector_rank": int(np.linalg.matrix_rank(projector)),
            "quantum_relative_entropy_between_any_two_accepted_lower_tags_nats": 0,
            "full_regional_quantum_relative_entropy": None}


def run(atlas, echo):
    boards = {level:read_board(atlas/(level+"-browse.csv.gz"),level) for level in ("l13","l202")}
    return {"law":"Reciprocal Seam v3", "units":"natural logarithms, nats",
            "signed_receipt_alphabet":["lower","upper"], "footprint_alphabet":GROUPS,
            "boards":boards, "frozen_sign_test":heldout(boards["l13"],boards["l202"]),
            "aligned_lower_code_register":lower_code_register(),
            "separate_three_mode_control":interval_echo(echo),
            "species_conditioned_e_mu_tau_divergences":None}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--atlas-data", type=Path, default=ATLAS)
    cli.add_argument("--interval-echo", type=Path, default=IE)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = run(args.atlas_data,args.interval_echo)
    serial = json.dumps(result,indent=2,allow_nan=False) + "\n"
    if args.verify:
        if serial != OUTPUT.read_text():
            raise SystemExit("Deposited entropy comparisons differ")
        print("Verified both footprint censuses, the frozen sign predictor and four three-mode release banks.")
    else:
        print(serial,end="")
