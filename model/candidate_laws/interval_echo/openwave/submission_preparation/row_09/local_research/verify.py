"""Read saved observer banks and reconstruct their finite computed verdicts."""

import argparse
import gzip
from hashlib import sha256
import json
from math import isclose, sqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent


def case_compare(cell, read, parent, far):
    bands = cell["aperture_and_spectrum"]
    opening = bands["zero_charge_opening_amplitude_allowance"]
    bright = bands["certified_off_light_one_mode_annihilator_bound"]
    intervals = {}
    for name, arm in cell["raw_records_by_arm"].items():
        bank = arm["record_by_read"][read]
        branch = bank["computed_probability_centers"][parent][far]
        accepted = sum(ports[0] for ports in branch[1][:-1:2])
        mass = sum(sum(exit_port) for regional in branch for exit_port in regional)
        numeric = bank["signed_roundoff_and_probability_difference_l1"]
        budget = sqrt(min(1.0, mass + numeric)) * (bright + opening)
        budget += arm["total_physical_amplitude_allowance"]
        interval = [
            max(0.0, sqrt(max(0.0, accepted - numeric)) - budget)**2,
            min(1.0, (sqrt(min(1.0, accepted + numeric)) + budget)**2),
        ] if bands["positive_calibrated_phase_lines_below_threshold"] else [0.0, 0.0]
        intervals[name] = interval
    return intervals["excited_parent"][0] - max(
        intervals["cold_parent"][1], intervals["cut_restored_at_detector"][1]
    )


def values(bank, key):
    return [
        sum(ports)
        for parent in bank[key]
        for far in parent
        for q in far
        for ports in q
    ]


def verify(record):
    sizes = set(record["panels"])
    assert sizes == {"21", "23", "45", "47"}
    assert "geometry_refusal" in record["panels"]["47"]
    checked, e_max, study = 0, 0.0, []
    for length, panel in record["panels"].items():
        if "geometry_refusal" in panel:
            continue
        for label, duty in panel.items():
            for hold, stock_rows in duty["holds"].items():
                for stock, row in stock_rows.items():
                    for setting, mouths in row["clock_banks"].items():
                        for width, cell in mouths.items():
                            for arm in cell["raw_records_by_arm"].values():
                                for bank in arm["record_by_read"].values():
                                    raw = values(bank, "computed_probability_centers")
                                    counts = values(bank, "counts_from_algebraic_law")
                                    assert len(counts) == len(raw)
                                    assert min(counts) >= 0 and all(type(c) is int for c in counts)
                                    assert sum(counts) == record["count_budget_per_original_bank"]
                                    assert abs(sum(raw) - 1) < 2e-11
                                    assert min(raw) > -2e-11
                                    e_max = max(
                                        e_max, bank["signed_roundoff_and_probability_difference_l1"]
                                    )
                                    checked += 1
                            for read, labels in cell["lower_source_excesses"].items():
                                for k, bound in labels.items():
                                    reading = case_compare(cell, read, 0, int(k == "far_minus"))
                                    assert isclose(reading, bound["computed"], abs_tol=2e-13, rel_tol=0)
                            value = cell["lower_source_excesses"]["parent_only"]["main"]
                            study.append((length, label, hold, stock, setting, width, value))
    return checked, e_max, study


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("receipt", type=Path)
    args = parser.parse_args()
    raw = gzip.decompress(args.receipt.read_bytes())
    data = json.loads(raw)
    for name in ("clock.py", "run.py", "design"):
        file = HERE / (name if name != "design" else "DESIGN.md")
        assert sha256(file.read_bytes()).hexdigest() == data["source_digests"][name]
    checked, allowance, study = verify(data)
    assert checked > 0 and len(study) > 0
    print(f"{checked} observer banks and {len(study)} comparisons verified")
    print(f"largest computed-to-sampling L1 distance {allowance:.10g}")
    print(f"decompressed receipt SHA-256 {sha256(raw).hexdigest()}")


if __name__ == "__main__":
    main()
