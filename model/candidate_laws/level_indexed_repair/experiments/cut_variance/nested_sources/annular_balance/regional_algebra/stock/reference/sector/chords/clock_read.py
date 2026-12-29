"""Test clock-rate and two-direction consistency on the measured local intervals."""

import gzip
import json
from fractions import Fraction
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SOLVER = run_path(str(HERE / "clock_fit.py"))
Echo, fit, error_bracket = (SOLVER[name] for name in ("Echo", "fit", "error_bracket"))
SETS = {
    "paced": ("paced",), "fast": ("fast",), "delayed": ("delayed",),
    "matched": ("paced", "delayed"), "all": ("paced", "delayed", "fast"),
}


def test(shots):
    rates = fit(shots)
    lower, upper = error_bracket(shots)
    return {
        "exact": rates is not None,
        "oneCredit": fit(shots, Fraction(1)) is not None,
        "leastErrorBracket": [str(lower), str(upper)],
        "commonUnitsPerCredit": {str(i): str(q) for i, q in sorted(rates.items())}
        if rates else None,
    }


def calibrate(groups):
    tests = {}
    for label, modes in SETS.items():
        shots = [shot for mode in modes for shot in groups[mode]]
        tests[label] = test(shots)
    return tests


def read():
    SOLVER["controls"]()
    data = json.loads(gzip.decompress((HERE / "readings.json.gz").read_bytes()))
    pooled, result, edge_tests = {}, {}, {}
    for source, records in data["sources"].items():
        depths = {}
        for key, row in records.items():
            depth, edge, way, mode = key.split("/")
            if mode == "blocked":
                assert "receive" not in row and "closingMirrorMarker" in row
                continue
            elapsed = row["receive"][1] - row["launch"][1]
            handling = row["mirrorOut"][1] - row["mirrorIn"][1]
            assert (elapsed, handling) == (row["span"], row["turnaround"])
            shot = Echo(row["caller"], row["mirror"], elapsed, handling)
            depths.setdefault(depth, {}).setdefault(mode, []).append(shot)
            pooled.setdefault(depth, {}).setdefault(mode, []).append(shot)
        for depth, groups in depths.items():
            assert all(len(shots) == 6 for shots in groups.values())
            result[f"{source}/{depth}"] = calibrate(groups)
            for label in ("matched", "all"):
                by_pair = {}
                for mode in SETS[label]:
                    for shot in groups[mode]:
                        pair = tuple(sorted((shot.caller, shot.mirror)))
                        by_pair.setdefault(pair, []).append(shot)
                edge_tests[f"{source}/{depth}/{label}"] = {
                    f"{i}-{j}": test(shots) for (i, j), shots in sorted(by_pair.items())
                }
    return {"triangles": result, "individualPairs": edge_tests,
            "sameAcrossSources": {d: calibrate(modes) for d, modes in pooled.items()}}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions when checking the records.")
    output = read()
    frozen = json.loads((HERE / "clock_results.json").read_text())
    assert output == frozen
    for key, groups in sorted(output["triangles"].items()):
        print(key, {label: (r["exact"], r["oneCredit"]) for label, r in groups.items()})
