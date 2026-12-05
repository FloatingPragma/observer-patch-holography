"""Which energy comparisons the settled records of the complete Level 1 and Level 2 spheres leave free.

From the RER root:

    python3 -B model/candidate_laws/reciprocal_seam/openwave/premises/free_body/identifiability.py

(i)  Energy comparisons between the settled stocks of two owners, classified by the change of (colour
     count, weak count, load, charge). A comparison is unchanged by an offset per conserved constituent,
     lambda_C N_C + lambda_W N_W, exactly when the colour and weak changes are zero.
(ii) Which phase directions the registered held-reference detector (coupled.joint_structure.held_plus,
     analyzer blades of joined_seam.current_epoch.probe_blades) resolves on one load-one stock: a common
     one-load phase, a colour-versus-weak phase and an upper-versus-lower phase, each a quarter turn.
Writes identifiability.json beside this file.
"""
import json
import os
import re
import sys
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
RER = Path(os.environ.get("RER_ROOT") or Path(__file__).resolve().parents[6])
sys.path.insert(0, str(RER))

RELEASE = "20261203-electric-seams-v1"
SEED = 2026120113
RUNS = RER / "model/candidate_laws/reciprocal_seam/runs"

# Per-class constituent content: (colour, weak, load, charge in thirds). A prepared code stock is coherent
# over the five codes against its held reference; it is listed by its sector range.
CLASSES = {
    "vacancy": [(0, 0, 0, 0)],
    "double": [(0, 2, 2, -3)],
    "formed weak half": [(0, 1, 1, 0), (0, 1, 1, -3)],
    "prepared code stock": [(1, 0, 1, 1), (0, 1, 1, 0), (0, 1, 1, -3)],
}


def owner_classes(level):
    with np.load(RUNS / f"level{level}-seed{SEED}.npz", allow_pickle=False) as z:
        rows = z["primary_rows"]
    out = []
    for r in rows:
        if r[1] == 0:
            out.append("vacancy")
        elif r[1] == 2:
            out.append("double")
        elif r[2] == 2:
            out.append("formed weak half")
        else:
            out.append("prepared code stock")
    return out


def pair_table(classes):
    counts = Counter(tuple(sorted(pair)) for pair in combinations(classes, 2))
    table, tally = [], Counter()
    for (a, b), n in sorted(counts.items()):
        deltas = sorted({(c2[0] - c1[0], c2[1] - c1[1], c2[2] - c1[2], c2[3] - c1[3])
                         for c1 in CLASSES[a] for c2 in CLASSES[b]})
        every = all(d[0] == 0 and d[1] == 0 for d in deltas)
        some = any(d[0] == 0 and d[1] == 0 for d in deltas)
        kind = "unchanged_by_every_constituent_offset" if every else "unchanged_only_for_matching_components" if some else "cross_sector"
        tally[kind] += n
        table.append({"pair": [a, b], "owner_pairs": n, "possible_change_colour_weak_load_charge3": deltas, "class": kind})
    return table, dict(tally)


def phase_directions():
    from model.candidate_laws.reciprocal_seam.coupled import joint_structure as js
    from model.experiments.joined_seam.current_epoch import probe_blades
    F = js.FIELD
    blades = list(probe_blades())
    names = [n for n, _ in blades]
    mats = [js.constant_matrix(b) for _, b in blades]
    powers = [F.one, js.I, js.I * js.I, js.I * js.I * js.I]  # i^k in the registered cyclotomic field

    def diag(exponents):
        return js.matrix([[powers[exponents[i] % 4] if i == j else F.zero for j in range(5)] for i in range(5)])

    def number(x):
        z = complex(np.exp(2j * np.pi / 60))
        value = sum(float(c) * z ** k for k, c in enumerate(reversed(x.to_list())))
        assert abs(value.imag) < 1e-12
        return str(Fraction(value.real).limit_denominator(1000))

    arms = {
        "idle": [0, 0, 0, 0, 0],
        "common one-load quarter phase": [1, 1, 1, 1, 1],
        "colour-versus-weak quarter phase": [0, 0, 0, 1, 1],
        "upper-versus-lower quarter phase": [0, 0, 0, 0, 1],
    }
    out = {"blades": len(blades)}
    for name, k in arms.items():
        plus = js.held_plus(diag(k), diag([-e for e in k]), mats, trace_flux=False)
        values = {blade: number(p) for blade, p in zip(names, plus)}
        out[name] = {"blades_per_reading": dict(sorted(Counter(values.values()).items())),
                     "blades_not_one_half": {b: v for b, v in values.items() if v != "1/2"}}
    return out


def compact(obj):
    text = json.dumps(obj, indent=1)
    return re.sub(r"\[\s+([-\w.,\s\"/]+?)\s+\]", lambda m: "[" + re.sub(r",\s+", ", ", m.group(1)) + "]", text) + "\n"


def main():
    result = {"release": RELEASE, "seed": SEED,
              "inputs": {"archived_rows_npz_sha256": {f"L{k}": sha256((RUNS / f"level{k}-seed{SEED}.npz").read_bytes()).hexdigest() for k in (1, 2)}}}
    for level in (1, 2):
        classes = owner_classes(level)
        table, tally = pair_table(classes)
        result[f"L{level}"] = {"owner_classes": dict(sorted(Counter(classes).items())), "owner_pairs_by_class": tally,
                               "owner_pair_comparisons": table}
    result["held_reference_phase_directions"] = phase_directions()
    text = compact(result)
    (HERE / "identifiability.json").write_text(text)
    print(text, end="")


if __name__ == "__main__":
    main()
