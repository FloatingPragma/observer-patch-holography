"""Measure four source-word frequencies across fresh unforced Level 1 preparations.

Historical replay of the registered December 1 preparation. Its material detector and archive identifiers belong to that acquisition.
"""
import argparse
from hashlib import sha256
import json
from math import log
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from scipy.stats import binomtest
from scipy.stats.contingency import odds_ratio

from ...experiments.neutral_current.native_preparation import NativePreparation, build_table
from ...particles.source_intervention import journals
from ...thermal_probes.work.work_probe import observed


HERE = Path(__file__).resolve().parent
LAW = HERE.parents[1]
OUT = HERE / "unforced-orientation.json"
ORIGINS = [0, 16, 1, 25]
FIRST_SEED = 2026300000
TRIALS = 262144


def summarize(counts):
    total = sum(counts)
    same = counts[0] + counts[3]
    if not total:
        return {"counts_00_01_10_11": counts, "total": 0}
    interval = binomtest(same, total).proportion_ci(confidence_level=0.95, method="exact")
    out = {"counts_00_01_10_11": counts, "total": total, "equal_orientations": same,
            "agreement_fraction": same / total, "seed_sampling_model_95pct": [interval.low, interval.high]}
    if min(counts) > 0:
        a, b, c, d = counts
        # Increase agreement by one probability unit while holding both individual
        # orientation marginals fixed: the normalized tangent is (+,-,-,+)/2.
        out["entropy_slope_nats_per_agreement_probability"] = log(b*c/(a*d))/2
        ci = odds_ratio([[a,b],[c,d]]).confidence_interval(confidence_level=0.95)
        out["conditional_odds_model_95pct_entropy_slope"] = [-log(ci.high)/2, -log(ci.low)/2]
    return out


def same_local_instrument(history, x, y):
    # Compare only readings at this booked 1–3 service and the preceding strict
    # transfers. A terminal single from a different formation is a different source.
    for owner, peer, own_bit, other_bit, required_birth in ((1, 3, y, x, 25), (3, 1, x, y, 0)):
        _, final, contacts = history(owner)
        assay = [e for e in contacts if e[1] == peer]
        if len(assay) != 1 or assay[0][2:] != (own_bit, other_bit, 0) or final != own_bit:
            return False
        births = [e for e in contacts if e[4] == 1]
        if own_bit:
            if len(births) != 1 or births[0][1] != required_birth or births[0][0] >= assay[0][0]:
                return False
        elif births:
            return False
    return True


def acquire(folder, table):
    native = NativePreparation(folder, table or build_table(folder), level=1, seed=FIRST_SEED, release="20261201-coupled-v2")
    scheduled = LAW / "runs/scheduled.cpp"
    exe = folder / "scheduled"
    subprocess.run(["c++", "-std=c++17", "-O3", scheduled, "-o", exe], check=True)
    populations = {name: [0]*4 for name in ("complementary_home_records",
                  "four_origin_receipts_at_observer_13", "matching_source_births_and_seam_1_3")}
    journal_digest = sha256()
    for seed in range(FIRST_SEED, FIRST_SEED + TRIALS):
        native.seed = seed
        rows = native.run({})
        a, b, c, d = (int(rows[origin, 0]) for origin in ORIGINS)
        if (a,b) not in ((0,2),(2,0)) or (c,d) not in ((0,2),(2,0)):
            continue
        x, y = a//2, c//2
        word = 2*x + y
        populations["complementary_home_records"][word] += 1
        recorded, _ = journals(native, rows, exe, folder)
        at_13 = recorded[13, ORIGINS]
        present = at_13 != 65535
        if not np.array_equal((at_13[present] >> 2) & 3, rows[ORIGINS,0][present]):
            raise ValueError("An arrival disagrees with its source")
        journal_digest.update(seed.to_bytes(8, "little") + at_13.tobytes())
        if not present.all():
            continue
        populations["four_origin_receipts_at_observer_13"][word] += 1
        history = observed(lambda owner: (tuple(map(int, native.graph[owner])), rows[owner]))
        if same_local_instrument(history, x, y):
            populations["matching_source_births_and_seam_1_3"][word] += 1
    return {"law": "Reciprocal Seam v3", "owners": len(native.graph), "origin_addresses": ORIGINS,
            "source_reader": 13, "first_seed": FIRST_SEED, "unforced_preparations": TRIALS,
            "native_material_sha256": native.kernel_hash,
            "journal_kernel_sha256": sha256(scheduled.read_bytes()).hexdigest(),
            "seed_and_observer13_four_receipts_sha256": journal_digest.hexdigest(),
            "populations": {k: summarize(v) for k,v in populations.items()},
            "interpretation": "Each seed selects ordinary material, ballots and terminal settings. "
            "The intervals invoke independent seed sampling. The narrowest cohort requires a "
            "specific receiver and two earlier tagged birth paths. A conditional frequency here "
            "does not identify a thermal vacuum or equal exterior multiplicities."}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--tables", type=Path)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    with TemporaryDirectory() as tmp:
        result = acquire(Path(tmp), args.tables)
    if args.verify:
        if result != json.loads(OUT.read_text()):
            raise ValueError("Unforced orientation frequencies or primary receipts differ")
        print("Verified the unforced source, the recorded words and the matched local births.")
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
