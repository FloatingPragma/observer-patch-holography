"""Exact first-arrival calibration and a held repeat at the additional station(s)."""
import argparse
import json
import math
from pathlib import Path
import subprocess
import sys

import numpy as np
from . import measure as m


def calibrate(chart, sites):
    """All 1/1000 crossings by integer arithmetic. Scale both fields by (3L)^n at step n."""
    c = chart.C.toarray().astype(int)
    seams, seeds = zip(*(m.port(chart, a) for a in sites))
    e = np.stack(seeds, axis=1).astype(int).astype(object)
    b = np.zeros((chart.F, len(sites)), dtype=object)
    incident = [np.flatnonzero(col) for col in c.T]
    border = [np.flatnonzero(row) for row in c]
    mult = math.lcm(*(int(n) for n in chart.area6))
    scale = 1
    transit = np.full((len(sites), len(sites)), -1, dtype=int)
    for n in range(m.LEG + 1):
        reached = (1000 * abs(e[list(seams)]).T >= scale) & (transit < 0)
        transit[reached] = n
        if n == m.LEG:
            break
        # bmid = L b - (2L/area6) C^T e. Updated b and e have scale 3L times the old scale.
        mid = mult * b
        for f, js in enumerate(incident):
            mid[f] -= ((2 * mult) // int(chart.area6[f])) * (c[js, f] @ e[js])
        e = (3 * mult) * e
        for j, fs in enumerate(border):
            if len(fs):
                e[j] += c[j, fs] @ mid[fs]
        b = 3 * mid
        scale *= 3 * mult
    return transit, np.where((transit >= 0) & (transit.T >= 0), transit + transit.T, -1)


def separate(calibration, sites, anchors, delta):
    """A missing leg is a separate outcome. All surviving finite stamps may differ by at most delta."""
    target = sites.index(25)
    near = np.ones(len(sites), dtype=bool)
    for a in anchors:
        t = calibration[sites.index(a)]
        finite = (t >= 0) & (t[target] >= 0)
        near &= (finite & (abs(t - t[target]) <= delta)) | ((t < 0) & (t[target] < 0))
    return set(np.array(sites)[near].tolist())


def needed(calibration, sites, delta, allowed):
    base = separate(calibration, sites, [0, 40], delta)
    all_near = separate(calibration, sites, [0, 40, *allowed], delta)
    distinguishable = base - all_near
    unresolved = {a: distinguishable & separate(calibration, sites, [a], delta) for a in allowed}
    # Nodes are remaining aliases. Breadth-first search certifies the least number
    # of additions required to match the entire allowed array for this target.
    frontier = {frozenset(distinguishable): ()}
    seen = set(frontier)
    while frozenset() not in frontier:
        following = {}
        for left, previous in frontier.items():
            for a in allowed:
                rest = left.intersection(unresolved[a])
                if rest in seen or rest in following:
                    continue
                following[rest] = previous + (a,)
        if not following:
            raise ValueError("Search failed to reach the complete array's resolution")
        seen.update(following)
        frontier = following
    return {"base_aliases": sorted(base), "whole_array_aliases": sorted(all_near),
            "minimal_additions_to_match_whole_array": list(frontier[frozenset()])}


def run(ldc):
    folder = ldc / "science/sphere_light"
    sys.path.insert(0, str(folder))
    import chart as charts
    import light
    wiring = charts.load_wiring(subprocess.check_output(["node", str(folder / "export_wiring.mjs"), "1"]))
    chart = charts.build(wiring)
    stepper = light.Stepper(chart)
    sites = [a for a in range(chart.owners) if chart.member[a] and any(not chart.bridge[s] for s in chart.outward(a)[1])]
    one_way, arr = calibrate(chart, sites)
    first = json.loads((m.HERE / "readings.json").read_text())
    for i, a in enumerate(sites):
        pair = [int(arr[sites.index(s), i]) for s in (0, 40)]
        assert [None if n < 0 else n for n in pair] == first["survey"]["receiver_0_and_40_ticks"][str(a)]
    allowed = [a for a in sites if a not in (0, 40, 25, 66)]
    remote = [a for a in allowed if all(one_way[sites.index(i), sites.index(j)] > 0
              for r in m.SITES for i,j in ((a,r),(r,a)))]
    outcome = {str(delta): needed(arr, sites, delta, allowed) for delta in (0, 1, 2)}
    distant = {str(delta): needed(arr, sites, delta, remote) for delta in (0, 1, 2)}
    extra = sorted({a for collection in (outcome, distant) for result in collection.values()
                    for a in result["minimal_additions_to_match_whole_array"]})
    with np.load(m.RER / m.archives.RUNS / f"level1-seed{m.SEED}.npz") as d:
        initial = d["electric"][chart.seam_a, chart.seam_slot].astype(float)
        source = m.source_records(d)
    pair_seam = int(chart.seam_of[3 * m.SITES[0] + source["birth"]["slots"][0]])
    exchanged = m.swap_term(5, 4)
    moved = [[m.LOADS[s], m.CHARGE_THIRDS[s]] for s in (exchanged.left, exchanged.right)]
    held = {}
    for a in extra:
        arms = {}
        for arm in ("retained", "displaced", "withheld_birth"):
            background = initial.copy(), np.zeros(chart.F)
            pointers = source["prebirth"] if arm == "withheld_birth" else source["settled"]
            samples = []
            for i, sign in enumerate((1, -1, 1)):
                if arm == "displaced" and i == 1:
                    pointers = moved
                    background[0][pair_seam] += exchanged.flux - exchanged.prior_flux
                selected = [s for s,p in zip(m.SITES, pointers) if m.tagged(p)]
                prediction = int(arr[sites.index(a), sites.index(selected[0])]) if selected else -1
                predicted = prediction if prediction >= 0 else None
                background, r = m.challenge(stepper, chart, background, a, selected, sign, m.INTERVAL * i)
                assert r["elapsed"] == predicted
                samples.append({**r,"predicted_elapsed":predicted})
            arms[arm] = samples
        held[str(a)] = arms
    return {"scope": "Localization of supplied fixed transponder inputs on the surveyed chart.",
            "source_receipt": "readings.json", "calibrations": len(sites) ** 2, "undetected_pairs": int((arr < 0).sum()),
            "tolerance_ticks_in_difference": outcome, "positive_two_legs_to_both_sites": distant,
            "number_of_eligible_remote_additions": len(remote), "additional_station_replays": held}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ldc", type=Path, default=m.RER.parent / "large-defect-collider")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = run(args.ldc.resolve())
    dst = m.HERE / "array.json"
    if args.write:
        dst.write_text(json.dumps(data, indent=2) + "\n")
    elif data != json.loads(dst.read_text()):
        raise ValueError("Array replay differs")
    print(data["positive_two_legs_to_both_sites"])
    for a,v in data["additional_station_replays"].items():
        print(a, {k:[r["elapsed"] for r in rows] for k,rows in v.items()})


if __name__ == "__main__":
    main()
