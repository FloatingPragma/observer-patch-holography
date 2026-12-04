"""Compare the same primary formation readout across sizes and chart directions."""

from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def compare():
    files = ("sphere_material.json", "defects.json", "provenance.json", "settled.json")
    raw = {name: (HERE/name).read_bytes() for name in files}
    material, direction, pins, settled = [json.loads(raw[name]) for name in files]
    release = pins["release"]
    assert material["release"] == direction["release"] == settled["release"] == release
    hemis = material["runs"]
    row = {}
    for name, run in hemis.items():
        assert run["manifest_sha256"] == pins["runs"][name]["manifest_sha256"]
        if not run["closure_certified"]:
            continue
        v = run["whole_sphere_inventory"]
        n, b = v["stations"], v["strict_repairs"]
        assert v["initial_nonunit"] - 2*b == v["terminal_nonunit"]
        row[name] = {"scope": "All reporting owners on a complete sphere, through primary settlement",
                     "stations": n, "formed_negative": b, "formed_neutral": b,
                     "formed_share": 2*b/n, "seed": run["seed"],
                     "manifest_sha256": run["manifest_sha256"]}

    def rates(x):
        n = x["origins"]
        assert sum(x["first_load_0_1_2"]) == n
        a, b = x["formed_half_negative_e"], x["formed_half_neutral"]
        return {"stations": n, "formed_negative": a, "formed_neutral": b,
                "formed_share": (a+b)/n, "retained_third": x["retained_single_plus_e_over_3"],
                "retained_third_share": x["retained_single_plus_e_over_3"]/n}

    windows = []
    for r in direction["runs"]:
        assert r["manifest_sha256"] == pins["runs"][r["run"]]["manifest_sha256"]
        windows.append({"run": r["run"], "seed": r["seed"], "manifest_sha256": r["manifest_sha256"],
                        "reporting_core": rates(r["core"]), "heard_from": rates(r["journal_origins"]),
                        "not_heard_from": rates(r["unreached_reporting"])})
    largest = direction["runs"][-1]
    assert largest["run"] == "level202-r7904"
    outer = largest["arrival_bands"][-1]
    assert outer["first_version"] == 4097 and outer["last_version"] == 7904
    angular = [rates(x) for x in outer["chart_sectors"][:6]]
    full = rates(outer["composition"])
    assert len(angular)==6 and all(sum(x[k] for x in angular) == full[k]
                                   for k in ("stations","formed_negative","formed_neutral","retained_third"))
    names = ("level8", "level10", "level13")
    estimate = sum(row[n]["formed_share"] for n in names)/len(names)
    measured = windows[-1]["reporting_core"]["formed_share"]
    large_closed_rec = settled["runs"]["level13"]
    assert large_closed_rec["closure_certified"] and large_closed_rec["manifest_sha256"] == row["level13"]["manifest_sha256"]
    complete = hemis["level13"]["whole_sphere_inventory"]
    known = large_closed_rec["receiver_history"]
    outside_extreme = complete["initial_nonunit"] - sum(known["loads_0_1_2"][::2])
    lower = 2*(complete["strict_repairs"] - outside_extreme//2)
    upper = 2*complete["strict_repairs"]
    assert 0 <= lower <= upper <= known["origins"]
    return {
        "level13_central_sealed_component": {
            "stations": known["origins"], "initial_nonunit_outside": outside_extreme,
            "formed_count_bounds": [lower, upper], "formed_share_bounds": [lower/known["origins"], upper/known["origins"]],
            "scope": "A repair uses both extreme endpoints in one enrolled component. Subtract the maximum formed share among all outside stations."
        },
        "release": release, "input_sha256": {name: sha256(raw[name]).hexdigest() for name in files},
        "complete_spheres": row,
        "open_level202_windows_same_preparation": windows,
        "level15_patch_note": "Not a closed sphere. A separate native geometry control; exclude it from the extrapolation.",
        "outer_level202_band": {"scope": "Centre's origin list, joined to each station's separate sharp detector reading. "
                                         "A band in arrival order, not an epoch of pair formation or a physical sky.",
                                "first_version": 4097, "last_version": 7904,"total": full, "sectors": angular},
        "bulk_rate_check": {
            "complete_levels": list(names),
            "equal_weight_formed_share_from_complete_levels": estimate,
            "largest_level202_reporting_core_formed_share": measured,
            "difference_in_percentage_points": 100*(estimate-measured),
            "scope": "Retrospective scale-transfer check. Shared seed within the complete spheres, one other seed "
                     "for the three nested apertures. Not a sampling interval or an estimate for the unobserved surface."}
    }


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--output", type=Path, default=HERE/"surface-statistics.json")
    p.add_argument("--verify", action="store_true")
    a = p.parse_args()
    result = json.dumps(compare(), indent=2)+"\n"
    if a.verify:
        if result != a.output.read_text():
            raise ValueError("Different comparison from the previous exact extraction")
    else:
        a.output.write_text(result)
