"""Test every mass and linear momentum calibration against each registered ring's clocks."""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import subprocess

from ..recoil_identifiability.audit import REGISTERED_CASES, measure, report_interval

HERE = Path(__file__).resolve().parent
REFERENCE = {"dirac-zero": Fraction(0), "dirac-light": Fraction(45, 100), "dirac-heavy": Fraction(13, 10)}


def rest_interval(readings):
    """Eliminate the squared momentum scale from all pairs of clock inequalities."""
    lower_rest, upper_rest = Fraction(0), None
    lower_witness, upper_witness = [], []
    for i, low, _ in readings:
        for j, _, high in readings:
            # At a fixed R the largest lower limit on the scale must be
            # at most the smallest upper limit. Test every such comparison.
            coefficient = 2 * (low / i**2 - high / j**2)
            bound = high**2 / j**2 - low**2 / i**2
            if coefficient == 0:
                if bound < 0:
                    return {"admissible": False, "conflict_signed_modes": [i, j]}
                continue
            limit = bound / coefficient
            if coefficient > 0 and (upper_rest is None or limit < upper_rest):
                upper_rest, upper_witness = limit, [i, j]
            if coefficient < 0 and limit > lower_rest:
                lower_rest, lower_witness = limit, [i, j]
    if upper_rest is not None and upper_rest < lower_rest:
        return {"admissible": False, "conflict_signed_modes": sorted(set(lower_witness + upper_witness))}
    return {"admissible": True, "lower_exact": lower_rest, "upper_exact": upper_rest}


def run(collider):
    replay = HERE.parent / "recoil_identifiability" / "replay.mjs"
    rows = json.loads(subprocess.check_output(["node", str(replay), str(collider), "--all"], text=True))
    if len(rows) != REGISTERED_CASES:
        raise ValueError("Incomplete registered replay")
    groups = defaultdict(list)
    receipt_hash = hashlib.sha256()
    for row in rows:
        low, high = measure(row)
        if high <= 0:
            raise ValueError("No positive-energy clock interval")
        key = (row["board"], row["fixture"], row["ports"], row["instrument"])
        groups[key].append((row["mode"], max(Fraction(0), low), high))
        receipt_hash.update(bytes.fromhex(row["digest"]))
    results = []
    for (board, tag, ports, instrument), readings in sorted(groups.items()):
        half = ports // 2
        if sorted(mode for mode, _, _ in readings) != [m for m in range(1-half, half) if m]:
            raise ValueError("Ring is missing a signed nonzero mode")
        if not any(low > 0 for _, low, _ in readings):
            raise ValueError("Clock readings cannot distinguish the scale from zero")
        fit = rest_interval(readings)
        item = dict(board=board, footprint=tag, ports=ports, instrument=instrument,
                    settings=len(readings), admits_common_mass=fit["admissible"])
        if fit["admissible"]:
            lo, hi = fit["lower_exact"], fit["upper_exact"]
            item["rest_energy_range_exchange_units"] = [
                report_interval((lo, lo))[0], None if hi is None else report_interval((hi, hi))[1]]
            if instrument in REFERENCE:
                value = REFERENCE[instrument]
                item["assigned_reference_in_exact_interval"] = lo <= value and (hi is None or value <= hi)
        else:
            item["conflicting_signed_modes"] = fit["conflict_signed_modes"]
            witness = [r for r in readings if r[0] in fit["conflict_signed_modes"]]
            if rest_interval(witness)["admissible"]:
                raise ValueError("Reported certificate fails to exclude a common mass")
            for cutoff in range(1, half):
                if not rest_interval([r for r in readings if abs(r[0]) <= cutoff])["admissible"]:
                    item["first_incompatible_absolute_mode_cutoff"] = cutoff
                    break
        results.append(item)
    stats = Counter((r["instrument"], r["admits_common_mass"]) for r in results)
    return {"construction": "Fresh one-stock modes on commissioned closed rings using catalogue wiring; reference spinors are assigned instruments.",
            "comparison": "For each circuit and instrument, seek all rest energies R >= 0 and one common positive squared momentum scale s with K_j^2 + 2 R K_j = j^2 s.",
            "units": "K and R are in inverse exchange exposures. The momentum unit is fitted independently on each circuit.",
            "coverage": "Two translation and four clock quadratures on all settings, simultaneous 99% Hoeffding budget under the registered sampling model.",
            "verified_settings": len(rows), "receipt_sha256": receipt_hash.hexdigest(),
            "ring_counts": {name: {"admissible": stats[name, True], "excluded": stats[name, False]}
                            for name in ["exchange", *REFERENCE]},
            "references_containing_assigned_mass": sum(r.get("assigned_reference_in_exact_interval", False) for r in results),
            "cases": results}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--collider", type=Path, required=True, help="Original archived collider source or data directory for this comparison")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    output = json.dumps(run(args.collider), indent=2) + "\n"
    path = HERE / "dispersion.json"
    if args.verify:
        if path.read_text() != output:
            raise SystemExit("Dispersion comparison differs from deposit")
        print("Verified every ring-mode receipt and the feasible mass sets.")
    else:
        path.write_text(output)
