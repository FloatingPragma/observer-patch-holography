"""Enrol two surviving donors and one control at ten new loadings."""

import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from record_scan import BASES, prepare_witness, read_exposure, readers, settle


def run(all_donors=False):
    records = []
    prefixes = {}
    first = (32, 34, 37)
    donors = [u for u in range(38) if u not in first] if all_donors else first
    for seed in (1901, 1879):
        opening, _ = prepare_witness(seed)
        outlets, sides = readers(opening)
        if all_donors:
            prefixes[seed] = {int(u): opening.words(u).tobytes().hex() for u in outlets}
        for name, base in BASES.items():
            for donor in donors:
                for dose in range(3, 13):
                    bank = settle(opening, base + [donor] * dose)
                    counts, collectors = read_exposure(
                        opening, bank, outlets, sides, keep=True
                    )
                    assert sum(counts) == len(base) + dose
                    records.append(
                        dict(
                            seed=seed,
                            background=name,
                            donor=donor,
                            dose=dose,
                            collectors=collectors,
                        )
                    )
    assert len(records) == 4 * len(donors) * 10
    plan = HERE / ("PREFIX_PLAN.md" if all_donors else "PLAN.md")
    result = dict(planSHA256=sha256(plan.read_bytes()).hexdigest(), arms=records)
    if all_donors:
        result["openingWords"] = prefixes
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    parser.add_argument("--remaining-donors", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Verification requires assertions")
    raw = json.dumps(run(args.remaining_donors), separators=(",", ":")).encode()
    path = HERE / ("remaining.json.gz" if args.remaining_donors else "books.json.gz")
    if args.record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("1400 native exposures" if args.remaining_donors else "120 native exposures")
