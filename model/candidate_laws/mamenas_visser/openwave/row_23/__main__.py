"""Run the two seeded observer laboratories and replay both stored receipts."""
import argparse
import gzip
import json
import math
from pathlib import Path

import numpy as np

from .measure import measure


HERE = Path(__file__).resolve().parent


def canonical(value):
    if isinstance(value, dict):
        return {k: canonical(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [canonical(v) for v in value]
    if isinstance(value, (bool, np.bool_)):
        return bool(value)
    if isinstance(value, (int, np.integer)):
        return int(value)
    if isinstance(value, (float, np.floating)):
        if not math.isfinite(value):
            raise ValueError("nonfinite detector result")
        return round(float(value), 12)
    return value


def receipts():
    raw = canonical(measure())
    summary = []
    for lab in raw:
        boards = []
        for board in lab["boards"]:
            chart = board["chart"]
            scans = {
                arm: [
                    {"parity": scan["parity"], "linewidth_per_clock_radian": scan["linewidth_per_clock_radian"],
                     "summary": full_board_summary(scan, board)}
                    for scan in series
                ]
                for arm, series in board["scans"].items()
            }
            boards.append({"cells": chart["cells"], "circuit_links": chart["size"],
                           "radius_99": chart["core"]["radius_99"],
                           "full_board_radius_99": board["full_board_core"]["radius_99"], "scans": scans})
        follow = lab["odd_precision"]
        summary.append({"seed": lab["seed"], "booking": lab["booking"], "calibration": lab["calibration"],
                        "boards": boards, "odd_precision": {"seed": follow["seed"],
                        "chart_radius_99": follow["chart"]["core"]["radius_99"],
                        "full_board_radius_99": follow["full_board_core"]["radius_99"],
                        "scans": [full_board_summary(s, follow) for s in follow["scans"]]}})
    data = (json.dumps(raw, separators=(",", ":"), allow_nan=False) + "\n").encode()
    result = (json.dumps(summary, indent=2, allow_nan=False) + "\n").encode()
    return data, result


def full_board_summary(scan, board):
    """Carry the independent off-circuit radius limit into the same measured onset."""
    result = dict(scan["summary"])
    bracket = result["first_crossing_kR_99"]
    if bracket is None:
        result["full_board_crossing_kR_99"] = None
    else:
        circuit = board["chart"]["core"]["radius_99"]
        full = board["full_board_core"]["radius_99"]
        result["full_board_crossing_kR_99"] = [bracket[i]*full[i]/circuit[i] for i in (0, 1)]
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--write", action="store_true", help="write the local receipt pair")
    mode.add_argument("--check", action="store_true", help="compare regenerated counts and summary read-only")
    args = parser.parse_args()
    counts, summaries = receipts()
    hist_file, summary_file = HERE / "counts.json.gz", HERE / "results.json"
    if args.write:
        hist_file.write_bytes(gzip.compress(counts, compresslevel=6, mtime=0))
        summary_file.write_bytes(summaries)
    elif args.check:
        if gzip.decompress(hist_file.read_bytes()) != counts or summary_file.read_bytes() != summaries:
            raise SystemExit("the checked-in counts or summary differ from the seeded replay")
    for lab in json.loads(summaries):
        board = lab["boards"][-1]
        runs = board["scans"]["native"]
        print(lab["seed"], board["circuit_links"], [
            (s["linewidth_per_clock_radian"], s["parity"], s["summary"]["first_crossing_kR_99"],
             s["summary"]["frozen_rejected"], s["summary"]["held"]) for s in runs])
    if args.check:
        print("Both local count receipts and summaries reproduced.")


if __name__ == "__main__":
    main()
