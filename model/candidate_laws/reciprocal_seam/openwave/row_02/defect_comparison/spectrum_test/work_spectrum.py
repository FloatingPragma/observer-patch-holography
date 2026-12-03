"""Can one affine combination of the two repair-work meters give three lepton masses?"""
import argparse
import csv
import gzip
import hashlib
import json
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
REFERENCE = "https://pdg.lbl.gov/2026/tables/rpp2026-sum-leptons.pdf"
# Published rest energies and quoted errors in MeV; used only as comparison windows.
LEPTONS = {
    "electron": ("0.51099895069", "0.00000000016"),
    "muon": ("105.6583755", "0.0000023"),
    "tau": ("1776.93", "0.09"),
}
LINES = {
    "fixed_site": [(1, b) for b in range(1, 5)],
    "fixed_bond_minus_site": [(s, s + 2) for s in range(1, 5)],
}


def audit_board(board, summary_name):
    source = HERE.parent / f"{board}-work-entropy.csv.gz"
    summary = json.loads((HERE.parent / summary_name).read_text())
    digest = hashlib.sha256(source.read_bytes()).hexdigest()
    if digest != summary["sha256_of_per_footprint_csv_gz"]:
        raise ValueError(f"Changed release input for {board}")
    meter_pairs = {}
    rows = 0
    with gzip.open(source, "rt", newline="") as stream:
        for row in csv.DictReader(stream):
            rows += 1
            if int(row["lower_z"]) == 0 or int(row["upper_z"]) != 0:
                continue
            pair = (int(row["site_work_gaps"]), int(row["bond_work_half_gaps"]))
            entry = meter_pairs.setdefault(pair, {"count": 0, "witness": int(row["component_id"])})
            entry["count"] += 1
    if rows != summary["footprints"]:
        raise ValueError(f"Incomplete footprint table for {board}")
    witnesses = {
        tag: [{"site": s, "bond_half": b, **meter_pairs[(s, b)]} for s, b in line]
        for tag, line in LINES.items()
    }
    # Use x=S, y=B−S. On a line of four consecutive inputs, two outputs
    # must land in the same one of three intervals. Their separation bounds
    # the coefficient in that direction by the largest interval diameter.
    site = [s for s, b in meter_pairs]
    excess = [b - s for s, b in meter_pairs]
    span = (max(site) - min(site)) + (max(excess) - min(excess))
    target = [(Fraction(m), Fraction(err)) for m, err in LEPTONS.values()]
    widest = 2 * max(err for _, err in target)
    min_separation = min((m2 - err2) - (m1 + err1)
                         for (m1, err1), (m2, err2) in zip(target, target[1:]))
    if not 0 < span * widest < min_separation:
        raise ValueError("The three-interval obstruction did not reproduce")
    return {
        "source_sha256": digest, "footprints_scanned": rows,
        "lower_only": sum(m["count"] for m in meter_pairs.values()),
        "distinct_work_pairs": len(meter_pairs), "two_four_point_lines": witnesses,
        "site_extent": [min(site), max(site)], "bond_minus_site_extent": [min(excess), max(excess)],
        "max_line_coefficient_MeV_if_every_candidate_in_three_windows": float(widest),
        "max_total_span_MeV_if_every_candidate_in_three_windows": float(span * widest),
        "min_gap_between_reference_windows_MeV": str(float(min_separation)),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = {"reference": REFERENCE, "mass_windows_MeV": LEPTONS,
              "map": "rest_energy = offset + a * site_work_gaps + b * bond_work_half_gaps",
              "scope": "Every lower-only footprint on the same board assigned to one of three PDG windows.",
              "boards": {board: audit_board(board, file)
                         for board, file in [("l13", "l13-summary.json"), ("l202", "l202-work-entropy.json")]}}
    encoded = json.dumps(result, indent=2) + "\n"
    if args.verify:
        if (HERE / "work-spectrum.json").read_text() != encoded:
            raise SystemExit("Work-spectrum receipt differs")
    else:
        print(encoded, end="")


if __name__ == "__main__":
    main()
