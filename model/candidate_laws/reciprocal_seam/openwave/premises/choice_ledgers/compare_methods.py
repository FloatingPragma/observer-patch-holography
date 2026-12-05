"""Row 01 seam gain: compare the Level 1 sphere readings of the two methods branch by branch.

From the RER root, after gain_sweep_ldc.mjs and gain_sweep_rer.py:
    python3 -B model/candidate_laws/reciprocal_seam/openwave/premises/choice_ledgers/compare_methods.py
Reads gain-sweep-ldc.json and gain-sweep-rer.json beside this script and writes compare-methods.json with
the joint distributions of the endpoint cuts and of the two receivers for every birth and gain.
"""
from collections import Counter
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
INPUTS = ("gain-sweep-ldc.json", "gain-sweep-rer.json")


def key_ldc(br):
    ab, rv = br["after_birth"], br["receivers_after_route"]
    return (tuple(br["stocks_after_birth"]), br["probability"],
            ab["endpoint_double"]["cut"], ab["endpoint_vacancy"]["cut"], ab["both_endpoints"]["cut"],
            rv["near_birth_region"]["cut"], rv["far_stop"]["cut"],
            tuple(sorted(br["gauss_residuals_after_route_e"].items())))


def key_rer(t):
    ab, rv = t["after_birth"], t["receivers_after_route"]
    return (tuple(t["stocks_double_vacancy_ends"]), t["probability"],
            ab["endpoint_double"]["cut"], ab["endpoint_vacancy"]["cut"], ab["both_endpoints"]["cut"],
            rv["near_birth_region"]["cut"], rv["far_stop"]["cut"],
            tuple(sorted((str(k), v) for k, v in t["gauss_residuals_after_route_e"].items())))


def main():
    raw = {name: (HERE / name).read_bytes() for name in INPUTS}
    ldc, rer_all = (json.loads(raw[name]) for name in INPUTS)
    rer = rer_all["level1_sphere"]
    assert ldc["release"] == rer_all["release"] and int(ldc["seed"]) == rer_all["seed"]
    assert [[b["birth"]["double"], b["birth"]["vacancy"]] for b in ldc["births"]] == rer["strict_births_from_archive"]
    checked, summary = 0, {}
    for lb, rb in zip(ldc["births"], rer["births"]):
        assert lb["route"] == rb["route"] and lb["compensators"] == rb["compensators"]
        for lg, rg in zip(lb["gains"], rb["gains"]):
            assert lg["gain"] == rg["gain"]
            left, right = Counter(map(key_ldc, lg["branches"])), Counter(map(key_rer, rg["terms"]))
            assert left == right, (lb["birth"], lg["gain"])
            checked += sum(left.values())
            receivers, ends = Counter(), Counter()
            for k, c in left.items():
                p = Fraction(k[1]) * c
                receivers[(k[5], k[6])] += p
                ends[(k[2], k[3])] += p
            summary.setdefault(lg["gain"], []).append({
                "birth": [lb["birth"]["double"], lb["birth"]["vacancy"]],
                "endpoint_cuts_double_vacancy": {f"({a}, {b})": str(p) for (a, b), p in sorted(ends.items())},
                "receivers_near_far": {f"({a}, {b})": str(p) for (a, b), p in sorted(receivers.items())}})
    out = {"schema": "reciprocal-seam.choice-ledgers.compare-methods.v1", "release": rer_all["release"],
           "seed": rer_all["seed"], "input_sha256": {name: sha256(raw[name]).hexdigest() for name in INPUTS},
           "preparation": rer_all["preparation"], "identical_branch_readings": checked,
           "registered_gain_one_copies_checked": ldc["registered_gain_one_copies_checked"], "per_gain": summary}
    (HERE / "compare-methods.json").write_text(json.dumps(out, indent=1) + "\n")
    print("identical branch readings:", checked)
    for g, rows in summary.items():
        print("gain", g)
        for row in rows:
            print("  ", row)


if __name__ == "__main__":
    main()
