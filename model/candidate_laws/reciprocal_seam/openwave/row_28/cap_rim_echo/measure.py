"""A finite cap-rim transponder test on the complete registered Level 3 sphere."""

import argparse
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys

import numpy as np

from ...row_29.forced_step import forced_step as archives

HERE = Path(__file__).resolve().parent
RER = HERE.parents[5]
RECEIPT = HERE / "readings.json"
LEVEL, SEED, WINDOW = 3, 2026120113, 60
TARGET_SHARES = (0.20, 0.35, 0.50)
FLOORS = (0.001, 0.01)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def crossing(values, floor):
    eligible = np.flatnonzero(abs(values) >= floor)
    return int(eligible[0]) if eligible.size else None


def steps(stepper, electric, ticks):
    """Evolve independent matched preparations in the columns."""
    electric = electric.copy()
    magnetic = np.zeros((stepper.C.shape[1], electric.shape[1]))
    for tick in range(ticks + 1):
        yield tick, electric
        if tick < ticks:
            stepper.step(electric, magnetic)


def acquire(ldc):
    folder = ldc / "science/sphere_light"
    sys.path.insert(0, str(folder))
    import chart as charts
    import light

    raw = subprocess.check_output(["node", str(folder / "export_wiring.mjs"), str(LEVEL)])
    wiring = charts.load_wiring(raw)
    graph, reverse, enrolled = archives.archive(LEVEL)
    for key, expected in (("peers", graph), ("back", reverse), ("enrolled", enrolled)):
        np.testing.assert_array_equal(wiring[key], expected)
    chart = charts.build(wiring)
    _, matrix, areas = light.operators(chart)
    sky = light.light_sky(chart, matrix, areas)
    stepper = light.Stepper(chart)
    home = chart.outward(0)[1]
    launch = int(home[~chart.bridge[home]][0])
    launch_face = int(chart.plus[launch])
    launched = chart.C[:, [launch_face]].toarray()
    traces = np.stack([e[:, 0].copy() for _, e in steps(stepper, launched, WINDOW)])
    parked = np.zeros_like(launched)
    assert all(np.count_nonzero(e) == 0 for _, e in steps(stepper, parked, WINDOW))
    reversed_trace = np.stack([e[:, 0].copy() for _, e in steps(stepper, -launched, WINDOW)])
    np.testing.assert_array_equal(reversed_trace, -traces)

    records = []
    for target in TARGET_SHARES:
        cap = (sky.face @ sky.owner[0]) >= 1 - 2 * target
        # The source's signed potential difference is a member of each regional algebra.
        assert cap[chart.plus[launch]] and cap[chart.minus[launch]]
        rim = np.flatnonzero(cap[chart.plus] != cap[chart.minus])
        complement = ~cap
        other_rim = np.flatnonzero(complement[chart.plus] != complement[chart.minus])
        np.testing.assert_array_equal(rim, other_rim)
        answer_fields = chart.C[:, chart.plus[rim]].toarray()
        home_reads = np.stack([e[launch].copy() for _, e in steps(stepper, answer_fields, WINDOW)])
        share = chart.area6[cap].sum() / chart.area6.sum()

        def ideal(s):
            return {
                "static_patch_ticks": round(2 * sky.radius_ticks * math.atanh(math.sqrt(s)), 6),
                "flat_radial_ticks": round(2 * sky.radius_ticks * math.sqrt(s), 6),
            }

        cases = []
        for floor in FLOORS:
            rows = []
            for col, seam in enumerate(rim):
                outward = crossing(traces[:, seam], floor)
                back = crossing(home_reads[:, col], floor) if outward is not None else None
                row = {
                    "seam": int(seam), "owners": [int(chart.seam_a[seam]), int(chart.seam_b[seam])],
                    "reply_face": int(chart.plus[seam]), "received": outward,
                    "reply_sign": int(np.sign(traces[outward, seam])) if outward is not None else None,
                    "returned": outward + back if back is not None else None,
                    "return_sign": int(np.sign(traces[outward, seam] * home_reads[back, col])) if back is not None else None,
                }
                rows.append(row)
            hits = [r for r in rows if r["returned"] is not None]
            ordered = sorted(hits, key=lambda r: (r["returned"], r["seam"]))
            assert ordered
            selected = ordered[len(ordered) // 2]
            check = paired_return(stepper, chart, launch, launched, selected, floor)
            times = [r["returned"] for r in hits]
            cases.append({"floor": floor, "detected_out": sum(r["received"] is not None for r in rows),
                          "detected_both": len(hits), "min_median_max_ticks": [min(times), float(np.median(times)), max(times)],
                          "two_way_replay": check, "stations": rows})
        records.append({"target_sky_share": target, "area_sixths": int(chart.area6[cap].sum()),
                        "total_area_sixths": int(chart.area6.sum()), "actual_area_share": round(float(share), 9),
                        "rim_seams": len(rim), "cap_templates": ideal(share), "complement_templates": ideal(1 - share),
                        "common_source_seam_at_t0": float(traces[0, launch]), "cases": cases})

    runs = RER / "model/candidate_laws/reciprocal_seam/runs"
    return {"release": "20261203-electric-seams-v1", "level": LEVEL, "seed": SEED,
            "release_manifest_sha256": sha(runs / "manifest.json"),
            "archived_sphere_sha256": sha(runs / f"level{LEVEL}-seed{SEED}.npz"),
            "collider_source_sha256": {f: sha(folder / f) for f in ["export_wiring.mjs", "chart.py", "light.py"]},
            "owners": chart.owners, "enrolled_component": chart.V,
            "clock": "One continuing comparison record per field step, declared c3 and c6.",
            "max_samples_after_launch_per_leg": WINDOW, "R_over_c_from_optical_lines_ticks": round(sky.radius_ticks, 6),
            "observer": 0, "launch_seam": launch, "launch_seam_peer": int(chart.seam_b[launch]),
            "launch_face": launch_face, "caps": records}


def paired_return(stepper, chart, home, source, case, floor):
    """Directly compare active and parked arms; two sign arms and an extra-wait control."""
    remote = case["seam"]
    answer = chart.C[:, case["reply_face"]].toarray().ravel()
    results = []
    for sign, wait in ((1, 0), (-1, 0), (1, 3)):
        electric = np.repeat(sign * source, 2, axis=1)
        magnetic = np.zeros((chart.F, 2))
        reception = None
        polarity = 0
        observed = None
        for tick in range(2 * WINDOW + wait + 1):
            if reception is None and abs(electric[remote, 0]) >= floor:
                reception = tick
                polarity = int(np.sign(electric[remote, 0]))
            if reception is not None and tick == reception + wait:
                electric[:, 0] += polarity * answer
            difference = electric[home, 0] - electric[home, 1]
            if abs(difference) >= floor:
                observed = tick
                break
            stepper.step(electric, magnetic)
        assert reception == case["received"] and observed == case["returned"] + wait
        assert np.sign(difference) == sign * case["return_sign"]
        results.append({"launch_sign": sign, "wait": wait, "remote_record": reception, "home_record": observed,
                        "home_difference": round(float(difference), 10)})
    return {"seam": remote, "owners": case["owners"], "arms": results}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ldc", type=Path, default=RER.parent / "large-defect-collider")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    out = acquire(args.ldc.resolve())
    if args.write:
        RECEIPT.write_text(json.dumps(out, indent=2) + "\n")
    elif json.loads(RECEIPT.read_text()) != out:
        raise ValueError("Replayed records differ from the frozen receipt")
    for cap in out["caps"]:
        print(cap["actual_area_share"], cap["rim_seams"], cap["cap_templates"],
              [(c["detected_both"], c["min_median_max_ticks"]) for c in cap["cases"]])


if __name__ == "__main__":
    main()
