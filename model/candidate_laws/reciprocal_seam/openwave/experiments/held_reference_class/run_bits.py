"""The recorded held-reference bits of the complete spheres under the registered law and under the uncharged arms.

Run from the RER root:
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -B \
        model/candidate_laws/reciprocal_seam/openwave/experiments/held_reference_class/run_bits.py --archive ARCHIVE

ARCHIVE is the `observations` folder of release 20261203-electric-seams-v1 (RUNS.md). For every home whose booked
held-reference comparison was acquired (payload 1, terminal status 1) the script recomputes the two recorded plus bits
(raw and corrected return) from the kernel's draw, `outcome(seed, key, 50 + arm, P)` of coupled/coupled_run.cpp,
written here from the C++ text, once with the registered law P (the calibration table, blades 22 and 23 at one half)
and once with the law of each uncharged arm. It also recomputes the kernel's choice of trial and blade as a check of
the rewritten draws. Level 2 is the run of the experiment; Levels 3 and 4 are larger samples of the same reading.

The kernel draws every recorded bit from the registered table. The bits therefore show which table the kernel
sampled. They are a diagnostic of the computation and carry no evidence for a declaration of the opening field.
Writes run-bits.json beside this file.
"""
import argparse
import hashlib
import json
import os
import sys
from pathlib import Path

import numpy as np

ROOT = Path(os.environ.get("RER_ROOT") or Path(__file__).resolve().parents[6])
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(HERE))

import reader_law_numeric as rl  # noqa: E402

LAW = ROOT / "model/candidate_laws/reciprocal_seam"
OUT = HERE / "run-bits.json"
RELEASE = "20261203-electric-seams-v1"
SEED = 2026120113
M = (1 << 64) - 1


def sha(b):
    return hashlib.sha256(b).hexdigest()


def mix(x):
    x &= M
    x = ((x ^ (x >> 30)) * 0xbf58476d1ce4e5b9) & M
    x = ((x ^ (x >> 27)) * 0x94d049bb133111eb) & M
    return x ^ (x >> 31)


def random_word(seed, ident, stream):
    return mix(seed ^ mix((ident + 0x9e3779b97f4a7c15) & M) ^ mix((stream + 0xd1b54a32d192ed03) & M))


def choice(seed, ident, stream, bound):
    floor = ((1 << 64) - bound) % bound
    k = 0
    while True:
        word = random_word(seed, ident, stream + k * 4096)
        if word >= floor:
            return word % bound
        k += 1


def uniform(seed, ident, stream):
    return (random_word(seed, ident, stream) >> 11) * 2.0 ** -53


def level(archive, n, tables, production):
    name = f"level{n}-seed{SEED}.npz"
    manifest = (archive / f"level{n}" / "manifest.json").read_bytes()
    files = json.loads(manifest)["files"]
    local = LAW / "runs" / name
    assert sha(local.read_bytes()) == files[f"level{n}/{name}"]["sha256"], "run file differs from the run manifest"
    with np.load(local, allow_pickle=False) as z:
        rows = z["primary_rows"]
    assert sha(np.ascontiguousarray(rows).tobytes()) == files[f"level{n}/material/rows.u8"]["sha256"]
    held = [a for a in range(len(rows)) if rows[a, 2] == 1 and rows[a, 22] == 1]
    setting_mismatch = registered_mismatch = 0
    flips = {arm: 0 for arm in ("Ua", "Ub")}
    margin = {arm: [] for arm in ("Ua", "Ub")}
    llr = {arm: 0.0 for arm in ("Ua", "Ub")}        # log likelihood of the recorded bits, registered over uncharged
    expected = {arm: 0.0 for arm in ("Ua", "Ub")}   # its expectation under the registered law
    examples = []
    for a in held:
        r = rows[a]
        chart, trial, blade = int(r[24]), int(r[29]), int(r[30])
        setting_mismatch += (choice(SEED, a, 32, 157) != trial) + (choice(SEED, a, 33, 24) != blade)
        for arm in range(2):
            u = uniform(SEED, a, 50 + arm)
            p = float(production[chart, trial, blade, arm])
            registered_mismatch += int(u < p) != int(r[31 + arm])
            for name_ in flips:
                pu = float(tables[name_][chart, trial, blade, arm])
                margin[name_].append(abs(pu - p))
                bit = int(r[31 + arm])
                llr[name_] += np.log(p / pu) if bit else np.log((1 - p) / (1 - pu))
                expected[name_] += p * np.log(p / pu) + (1 - p) * np.log((1 - p) / (1 - pu))
                if int(u < pu) != int(r[31 + arm]):
                    flips[name_] += 1
                    if name_ == "Ua" and len(examples) < 6:
                        examples.append({"owner": a, "return_arm": ["raw", "corrected"][arm], "chart": chart,
                                         "trial": trial, "blade": blade, "recorded_plus_bit": int(r[31 + arm]),
                                         "draw": u, "registered_probability": p, "uncharged_arm_probability": pu})
    bits = 2 * len(held)
    return {
        "inputs": {"run_manifest": f"observations/level{n}/manifest.json", "run_manifest_sha256": sha(manifest),
                   "run_file": f"runs/{name}", "run_file_sha256": files[f"level{n}/{name}"]["sha256"],
                   "rows_u8_sha256": files[f"level{n}/material/rows.u8"]["sha256"]},
        "owners": int(len(rows)), "load_one_homes": int((rows[:, 0] == 1).sum()),
        "acquired_held_reference_comparisons": len(held), "recorded_plus_bits": bits,
        "kernel_trial_and_blade_choices_that_differ_from_the_rows": int(setting_mismatch),
        "bits_that_differ_under_the_registered_law": int(registered_mismatch),
        "bits_that_differ_under_the_uncharged_arm": flips,
        "log_likelihood_of_the_recorded_bits_registered_over_uncharged": {k: float(v) for k, v in llr.items()},
        "expected_log_likelihood_ratio_under_the_registered_law": {k: float(v) for k, v in expected.items()},
        "expected_number_of_differing_bits_sum_of_probability_gaps": {k: float(np.sum(v)) for k, v in margin.items()},
        "settings_whose_probability_differs_by_more_than_1e-9": {k: int(np.sum(np.array(v) > 1e-9)) for k, v in margin.items()},
        "largest_probability_gap_on_a_recorded_setting": {k: float(np.max(v)) for k, v in margin.items()},
        "first_differing_records_arm_Ua": examples,
    }


def main():
    cli = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    cli.add_argument("--archive", type=Path, required=True)
    cli.add_argument("--levels", type=int, nargs="+", default=[2, 3, 4])
    args = cli.parse_args()
    tables, _ = rl.arm_tables()
    production = rl.registered_table().copy()
    production[:, :, 22:, :] = 0.5
    assert float(np.max(np.abs(tables["C"] - production))) < 1e-12, "arm C is not the production law"
    report = {"release": RELEASE, "seed": SEED,
              "note": "the kernel draws every recorded bit from the registered table (coupled/coupled_run.cpp), so "
                      "these bits show which table the kernel sampled: a diagnostic of the computation",
              "calibration_table_sha256": rl.TABLE_SHA256,
              "kernel_source_sha256": sha((LAW / "coupled/coupled_run.cpp").read_bytes()),
              "arm_C_law_largest_difference_from_production_table": float(np.max(np.abs(tables["C"] - production))),
              "levels": {str(n): level(args.archive, n, tables, production) for n in args.levels}}
    OUT.write_text(rl.compact(report))
    for n, r in report["levels"].items():
        print(f"Level {n}: {r['acquired_held_reference_comparisons']} comparisons, {r['recorded_plus_bits']} bits; "
              f"setting mismatches {r['kernel_trial_and_blade_choices_that_differ_from_the_rows']}; registered law "
              f"{r['bits_that_differ_under_the_registered_law']}; uncharged {r['bits_that_differ_under_the_uncharged_arm']}; "
              f"expected {r['expected_number_of_differing_bits_sum_of_probability_gaps']}; log likelihood ratio "
              f"{r['log_likelihood_of_the_recorded_bits_registered_over_uncharged']} (expected "
              f"{r['expected_log_likelihood_ratio_under_the_registered_law']})")


if __name__ == "__main__":
    main()
