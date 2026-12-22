"""Infer the direction of each measured daughter channel and audit the assignment."""
import argparse
from functools import lru_cache
from hashlib import sha256
from itertools import combinations, permutations
import json
import math
from pathlib import Path

import numpy as np
from scipy.stats import beta


HERE = Path(__file__).resolve().parent
FAMILY = HERE.parents[4] / "experiments/mamenas_visser_family_measurements"
INPUTS = {
    "electron_prediction/cyclic_service/results.json":
        "440378f9c1b876845605450a370220c61eb48afe30c1e47c6a3c6c52131f460b",
    "family_hypotheses/charged_leptons/results.json":
        "dee56db9e95ecfb2b23334a6a4614dc277a67e2fe9f804ee8161db4d3eba3ce1",
}
TAGS = range(3)
ALPHA = 0.01
ELECTRON = 0.51099895069
ELECTRON_SIGMA = 0.00000000016


def load_receipt(name):
    data = (FAMILY / name).read_bytes()
    if sha256(data).hexdigest() != INPUTS[name]:
        raise ValueError(f"Input receipt changed: {name}")
    return json.loads(data)


def collect_returns(daughter, n, setting):
    for duration, bank in daughter["banks"].items():
        counts = np.asarray(bank["counts"], dtype=int)
        if counts.shape != (3, 10) or counts.min() < 0 or any(counts.sum(axis=1) != n):
            raise ValueError("Incomplete matched-return panel")
        yield {**setting, "duration": int(duration), "trials_per_tag": n,
               "resolved_counts": counts[:, 6:9].tolist(), "unknown": counts[:, 9].tolist()}


def collect_cold(arm, n, setting):
    for duration, shot in arm.items():
        hits = {}
        for row in shot["terminal_records"]:
            tag, initial_mode = row["start_tag_mode"]
            if initial_mode != 0:
                continue
            c = np.asarray(row["accepted_refused__tag__no_soft_resolved__Yplus_minus"], dtype=int)
            if c.shape != (2, 3, 3, 2) or c.min() < 0 or c.sum() != n or tag in hits:
                raise ValueError("Incomplete or repeated vacuum launch")
            # Sum both refusal flags and both work-pointer signs.
            hits[tag] = c[:, :, 2, :].sum(axis=(0, 2)).tolist()
        if set(hits) != set(TAGS):
            raise ValueError("The vacuum bank must contain all three preparations")
        yield {**setting, "duration": int(duration), "trials_per_tag": n,
               "resolved_counts": [hits[i] for i in TAGS], "unknown": [0, 0, 0]}


def collect_panels(cyclic, cold):
    for chart, run in cyclic["runs"].items():
        for mesh, data in run["meshes"].items():
            for lab, station in zip("AB", data["labs"], strict=True):
                yield from collect_returns(station["daughter"], cyclic["pair_shots"],
                                           dict(arm="matched_return", chart=chart, mesh=int(mesh), lab=lab))
    for lab, station in zip("AB", cyclic["direct_control"], strict=True):
        yield from collect_returns(station["daughter"], cyclic["pair_shots"],
                                   dict(arm="common_turn", chart="common", mesh=64, lab=lab))
    for chart, data in cold["readings"].items():
        arms = ["passive_matched"] if chart == "L13_direct" else ["passive_matched", "cold_passive_grid"]
        for arm in arms:
            for lab, station in zip("AB", data["stations"], strict=True):
                yield from collect_cold(station["arms"][arm], cold["shots_per_input"],
                                        dict(arm=arm, chart=chart, mesh=cold["mesh"], lab=lab))


@lru_cache(maxsize=1024)
def interval(hits, unknown, n, tail):
    """Outer bounds allow all unknown launches to conceal the event."""
    if not 0 <= hits <= hits + unknown <= n:
        raise ValueError("Invalid event or refusal count")
    low = beta.ppf(tail, hits, n - hits + 1) if hits else 0.0
    possible = hits + unknown
    high = beta.isf(tail, possible + 1, n - possible) if possible < n else 1.0
    precision = 10**12
    return math.floor(low * precision) / precision, math.ceil(high * precision) / precision


def decode(counts, unknown, n, tail):
    bounds = {(i, j): interval(counts[i][j], unknown[i], n, tail)
              for i in TAGS for j in TAGS if i != j}
    edges = []
    comparisons = []
    for i, j in combinations(TAGS, 2):
        ij, ji = bounds[i, j], bounds[j, i]
        diff = [ij[0] - ji[1], ij[1] - ji[0]]
        comparisons.append({"pair": [i, j], "forward": list(ij), "reverse": list(ji),
                            "difference": diff})
        if diff[0] > 0:
            edges.append([i, j])
        elif diff[1] < 0:
            edges.append([j, i])
    # List tags from least to most outgoing. A detected arrow must point down.
    orders = [list(order) for order in permutations(TAGS)
              if all(order.index(source) > order.index(target) for source, target in edges)]
    margin = min((bounds[i, j][0] - bounds[j, i][1] for i, j in edges), default=None)
    return {"comparisons": comparisons, "directions": edges, "compatible_orders": orders,
            "smallest_excess": margin if len(edges) == 3 else None}


def unmask(cyclic, panels):
    readouts = {}
    for chart, run in cyclic["runs"].items():
        readouts[chart] = {}
        for lab, station in zip("AB", run["meshes"]["64"]["labs"], strict=True):
            selected = [p["compatible_orders"] for p in panels
                        if p["arm"] == "matched_return" and p["chart"] == chart and p["lab"] == lab]
            if not selected or any(len(s) != 1 or s != selected[0] for s in selected):
                readouts[chart][lab] = {"agreed_order": None}
                continue
            order = selected[0][0]
            tag = order[0]
            records = {entry["tag"]: entry for entry in station["physical"].values()}
            recoil = records[tag]["recoil"][0]
            lo, hi = recoil["counting_interval"]
            probe = station["charge_spin"][tag]
            spin_x = probe["spatial_spinor"]["positive_negative_refused_X_Y"][0]
            charge = probe["-1"]
            readouts[chart][lab] = {
                "agreed_order": order, "selected_tag": tag,
                "negative_charge": [charge["charge"] - charge["charge_radius"],
                                    charge["charge"] + charge["charge_radius"]],
                "spin_commutator_X_positive_negative_refused": spin_x,
                "recoil_MeV_c2": recoil["MeV_c2"], "recoil_counting_interval": [lo, hi],
                "covers_reference_band": lo <= ELECTRON - ELECTRON_SIGMA and ELECTRON + ELECTRON_SIGMA <= hi,
            }
    return readouts


def run():
    cyclic = load_receipt("electron_prediction/cyclic_service/results.json")
    cold = load_receipt("family_hypotheses/charged_leptons/results.json")
    if cold["cyclic_sha256"] != INPUTS["electron_prediction/cyclic_service/results.json"]:
        raise ValueError("Cold record refers to a different preparation")
    panels = list(collect_panels(cyclic, cold))
    tail = ALPHA / (12 * len(panels))
    for panel in panels:
        panel.update(decode(panel["resolved_counts"], panel["unknown"], panel["trials_per_tag"], tail))
    return {
        "schema": "mv_electron_role_readout_v1",
        "inputs_sha256": INPUTS, "protocol_sha256": sha256((HERE / "PROTOCOL.md").read_bytes()).hexdigest(),
        "family_error": ALPHA, "one_sided_tail": tail, "panels": panels,
        "mass_standard": cyclic["single_anchor"] | cyclic["physical_inputs"],
        "electron_reference_MeV_c2": [ELECTRON, ELECTRON_SIGMA], "after_decoding": unmask(cyclic, panels),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    action = parser.add_mutually_exclusive_group(required=True)
    action.add_argument("--check", action="store_true")
    action.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    path = HERE / "results.json"
    if args.check:
        if json.loads(path.read_bytes()) != result:
            raise SystemExit("Stored electron-role readout differs from replay")
    else:
        path.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    print(f"Verified {len(result['panels'])} independent-station settings from the two detector receipts.")


if __name__ == "__main__":
    main()
