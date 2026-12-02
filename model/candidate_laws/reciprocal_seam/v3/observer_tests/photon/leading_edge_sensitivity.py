"""Repeat the held-code detector at the two booked sources with independent preparations."""
import argparse
from hashlib import sha256
import json
from math import log, sqrt
from pathlib import Path

import numpy as np

from ....coupled.spin_test.native import NUMERIC_OFFSET, PROBABILITIES
from ....experiments.neutral_current.native_preparation import TABLE_HASH
from ....openwave.row_28.beacon_area.measure import booked_link
from ....openwave.row_30.cross_level import RUNS, level202_rows, require
from ...particles.measure import CONTRACT_SHA, native_weights


HERE = Path(__file__).resolve().parent
SHOTS = 524_288
SEED = 2026120209
BLADE = "33-44"
RECEIPT = HERE / "leading-edge-sensitivity.json"


def measure(material, tables, contract_path):
    selection = json.loads((HERE / "two-path-emission.json").read_text())
    release = json.loads((RUNS / "level202-r3000/level202-central.json").read_text())
    reader = level202_rows(material, release)

    def row(key):
        return reader(np.uint64(key))

    table = tables.read_bytes()
    contract_bytes = contract_path.read_bytes()
    require(sha256(table).hexdigest() == TABLE_HASH, "Native response table differs")
    require(sha256(contract_bytes).hexdigest() == CONTRACT_SHA, "Native port/analyzer dictionary differs")
    contract = json.loads(contract_bytes)
    probabilities = np.frombuffer(table, dtype="<f8", offset=NUMERIC_OFFSET,
                                  count=PROBABILITIES).reshape(120, 157, 24, 2)
    axes = contract["analyzers"]
    trials = contract["trials"]
    net = selection["receiver_offset"]
    remote = row(net)[1]
    require(remote[2] == 0 and list(remote[37:40]) == [255] * 3,
            "Central preparations or booked-copy readouts changed")
    weights, _ = native_weights()
    # Each weighted comparison uses these two signed, chart-corrected
    # populations at all 12 ports. The two sources and two projections are
    # preselected, with a single 99% bound across all four reported contrasts.
    family_size = 2 * len(selection["panels"])
    rng = np.random.default_rng(SEED)
    ports = np.arange(12)
    result = []
    for selected in selection["panels"]:
        source = selected["source_offset"]
        booking = booked_link(source, row)
        peer = booking["receiver"]
        require(peer == selected["booked_peer_offset"] and peer != net,
                "Material copy destination changed")
        chart = int(row(source)[1][24])
        observed = probabilities[chart]
        contrast = np.abs(observed[1:] - observed[0])
        maximum = []
        for arm in (0, 1):
            index, axis = np.unravel_index(np.argmax(contrast[:, :, arm]), contrast[:, :, arm].shape)
            maximum.append({"maximum_intervention_probability_change": float(contrast[index, axis, arm]),
                            "trial": int(index + 1), "analyzer": axes[axis]})

        perm = contract["chart_action_order"][chart]
        chart_trials = [[trials.index([[perm[int(port)], sign]]) for sign in (1, -1)] for port in ports]
        p = observed[np.array(chart_trials), axes.index(BLADE), 1]
        hits = rng.binomial(SHOTS, p)
        projections = {}
        for direction in ("Q", "Y"):
            w = weights[direction]
            expected = float(w @ (p[:, 0] - p[:, 1]))
            value = float(w @ (hits[:, 0] - hits[:, 1])) / SHOTS
            radius = sqrt(log(2 * family_size / 0.01) * float(w @ w) / SHOTS)
            require(abs(value - expected) <= radius, "Cohort outside simultaneous counting bound")
            projections[direction] = {"predicted": expected, "read_from_clicks": value,
                                      "simultaneous_99_percent_halfwidth": radius}
        result.append({
            "source_offset": source, "booked_receiver_offset": peer, "native_chart": chart,
            "raw_and_corrected_detector_sensitivity": maximum,
            "preselected_signed_trials_by_source_port": chart_trials,
            "corrected_click_counts_plus_minus_at_booked_peer": hits.tolist(),
            "corrected_contrasts_at_booked_peer": projections,
        })
    return {
        "central_receiver_offset": net, "registered_two_path_sources": result,
        "matched_preparations_per_port_and_sign": SHOTS, "random_seed": SEED,
        "corrected_analyzer": BLADE, "material_table_sha256": TABLE_HASH,
        "chart_dictionary_sha256": CONTRACT_SHA,
        "central_source_dependent_booked_copy": False,
        "scope": "Fresh repeated detector preparations on two realized bookings. Q and Y are weighted sums of separate port measurements on held stock. The tested terminal writes go to the booked peers. Observer 0 has no readout of those writes. A field-front arrival is unavailable.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("material", type=Path)
    parser.add_argument("tables", type=Path)
    parser.add_argument("contract", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    report = measure(args.material, args.tables, args.contract)
    if args.verify:
        require(report == json.loads(RECEIPT.read_text()), "Detector sensitivity replay differs")
    else:
        print(json.dumps(report, indent=2))
