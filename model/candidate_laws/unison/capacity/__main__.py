"""Replay all conditional witnesses and the independent small cut."""

import argparse
import json
from . import bound, small

parser = argparse.ArgumentParser()
parser.add_argument("--write", action="store_true")
opts = parser.parse_args()
report = bound.audit()
report["two_levels"] = small.audit()
file = small.HERE / "results.json"
if opts.write:
    file.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
else:
    saved = json.loads(file.read_text())

    def check(a, b):
        if isinstance(a, dict):
            assert a.keys() == b.keys()
            for name in a:
                check(a[name], b[name])
        elif isinstance(a, list):
            for left, right in zip(a, b, strict=True):
                check(left, right)
        elif isinstance(a, float):
            assert abs(a - b) <= 1e-12 * abs(b)
        else:
            assert a == b

    check(report, saved)
for row in report["paths"]:
    print(row["seed"], row["qubits_per_corner"], row["finite_flag_or_tail_upper"])
for row in report["any_path_through_horizon"]:
    print(
        row["level"],
        row["qubits_per_corner"],
        row["report_radius"],
        row["pointer_bits"],
    )
print(report["two_levels"])
