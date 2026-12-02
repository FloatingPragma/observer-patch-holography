"""Test which remote material expectations observer 0's certified v3 records determine."""

import argparse
from hashlib import sha256
import json
from math import ceil, log, sqrt
from pathlib import Path

import numpy as np

from ...coupled.spin_test.native import NUMERIC_OFFSET, PROBABILITIES
from ..observer_tests.photon.full_history_intervention import compare


HERE = Path(__file__).resolve().parent
COPIES = 131_072
DETECTOR_SEED = 20_261_202


def measure(material, table_path):
    # Recompile both material preparations, check the journal-column identity,
    # and rerun the shared full central history against the release hash.
    intervention = compare(material, table_path)
    original = HERE.parent / "observer_tests/photon/full-history-intervention.json"
    if intervention != json.loads(original.read_text()):
        raise ValueError("The selected preparation or full central journal differs")
    keys = np.memmap(material / "keys.u64", mode="r", dtype="<u8")
    rows = np.memmap(material / "rows.u8", mode="r", dtype="u1", shape=(len(keys), 48))
    owners = [intervention[k] for k in ("source_offset", "booked_peer_offset", "observer_0_offset")]
    indices = np.searchsorted(keys, np.asarray(owners, dtype=np.uint64))
    if list(keys[indices]) != owners or len(set(owners)) != 3:
        raise ValueError("The two affected stations must differ from the central observer")
    source_id, _, home_id = indices
    local = rows[home_id]
    if int(local[33]) != 255 or any(int(value) != 255 for value in local[37:44]):
        raise ValueError("The central released row contains a material receive or clock read")
    chart = int(rows[source_id, 24])
    table = np.frombuffer(table_path.read_bytes(), dtype="<f8", offset=NUMERIC_OFFSET,
                          count=PROBABILITIES).reshape(120, 157, 24, 2)
    arms = intervention["arms"]
    if arms[0]["analyzer"] != arms[1]["analyzer"]:
        raise ValueError("Expected a common analyzer for the two remote preparations")
    # The native threshold rule compares a 53-bit uniform with the corrected
    # response. Its exact mass is the fraction of grid points below the cutoff.
    scale = 1 << 53
    thresholds = [ceil(scale * np.clip(table[chart, arm["trial"], arm["analyzer"], 1], 0, 1))
                  for arm in arms]
    if thresholds[0] >= thresholds[1]:
        raise ValueError("No positive corrected-bit contrast in the registered target")
    rng = np.random.Generator(np.random.PCG64(DETECTOR_SEED))
    draws = rng.integers(0, scale, size=COPIES, dtype=np.int64)
    counts = [int(np.count_nonzero(draws < threshold)) for threshold in thresholds]
    changed = int(np.count_nonzero((draws >= thresholds[0]) & (draws < thresholds[1])))
    if changed != counts[1] - counts[0]:
        raise ValueError("Matched contrast disagrees with the remote reading counts")
    delta = (thresholds[1] - thresholds[0]) / scale
    # Two probabilities and their paired contrast are three Bernoulli means.
    halfwidth = sqrt(log(2 * 3 / 0.01) / (2 * COPIES))
    expected = [p/scale for p in thresholds] + [delta]
    if max(abs(n/COPIES - p) for n, p in zip([*counts, changed], expected)) > halfwidth:
        raise ValueError("Conditional detector cohort differs from its calibrated kernel")
    return {
        "schema": "reciprocal-seam-v3.conditional-material-field.v1",
        "source_offset": owners[0], "booked_peer_offset": owners[1], "observer_0_offset": owners[2],
        "chart": chart, "analyzer": arms[0]["analyzer"],
        "source_preparation_trials": [a["trial"] for a in arms],
        "native_response_table_sha256": intervention["input_sha256"]["native_response_table"],
        "material_input_sha256": intervention["input_sha256"]["rows.u8"],
        "unchanged_central_row_sha256": sha256(local.tobytes()).hexdigest(),
        "central_clock_or_booked_peer_read_in_local_material_row": False,
        "unchanged_central_history": intervention["shared_central_output"],
        "replay_receipt": "../observer_tests/photon/full-history-intervention.json",
        "corrected_click_native_thresholds_over_2_to_53": thresholds,
        "corrected_click_probabilities": expected[:2],
        "signed_means_for_2_bit_minus_1": [2*p-1 for p in expected[:2]],
        "binary_total_variation_distance": delta,
        "least_possible_worst_arm_absolute_probability_error": delta/2,
        "least_possible_worst_arm_absolute_signed_mean_error": delta,
        "matched_detector_control": {
            "copies_per_arm": COPIES, "detector_seed": DETECTOR_SEED,
            "corrected_click_counts": counts, "copies_with_a_changed_read": changed,
            "empirical_difference_of_click_frequencies": changed/COPIES,
            "joint_99_percent_Hoeffding_halfwidth_under_independent_copies": halfwidth,
        },
        "scope": "The preparation setting changes at the remote emitter and is absent from observer 0's data. The target is its booked peer's corrected-bit expectation in each arm, conditional on that setting. Only the source and receiving peer terminal rows can change. Observer 0 has the same certified sharp catalogue and complete local material row for all matched terminal detector draws. Any fixed decoder on this input gives a single Bernoulli probability; the midpoint of the two arm probabilities attains the stated minimum worst-arm error. A decoder given the remote setting, a prior-weighted mixture, joint correlations, or predictions restricted to observer 0's own measurements is a different target. No spacetime distance or physical signal speed is used.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("material", type=Path)
    parser.add_argument("tables", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    output = measure(args.material, args.tables)
    if args.verify:
        if output != json.loads((HERE / "field-identifiability.json").read_text()):
            raise ValueError("Different observer field-identifiability result")
    else:
        print(json.dumps(output, indent=2))
