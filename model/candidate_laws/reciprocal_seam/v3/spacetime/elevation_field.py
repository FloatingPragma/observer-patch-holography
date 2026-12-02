"""Test the native material response of observer 0 to its named elevation landmark."""

import argparse
from hashlib import sha256
import json
from math import ceil, log, sqrt
from pathlib import Path

import numpy as np

from ...coupled.spin_test.archive import random_words
from ...coupled.spin_test.native import NUMERIC_OFFSET, PROBABILITIES
from ...experiments.neutral_current.native_preparation import TABLE_HASH
from ...openwave.row_30.cross_level import RUNS, central_reads, level202_rows, require
from ..observer_tests.photon.full_history_intervention import JOURNAL_COLUMNS, prepared_rows
from ..observer_tests.photon.two_path_emission import held_stock_panel


HERE = Path(__file__).resolve().parent


def audit(material, table_path):
    run_dir = RUNS / "level202-r3000"
    run = json.loads((run_dir / "level202-central.json").read_text())
    bearings = json.loads((HERE / "range-bearing.json").read_text())
    home = bearings["observer_offset"]
    target, *anchors = bearings["landmarks_by_native_slot"]
    rows = level202_rows(material, run)
    near, central = rows(home)
    require(tuple([target, *anchors]) == near == tuple(run["supplier_offsets_by_native_slot"]),
            "Direction experiment refers to a different set of landmarks")
    receipts = central_reads(run_dir / run["journal"], run, max_version=1)
    require(all(receipts[k] == (1, slot, int(rows(k)[1][0])) for slot, k in enumerate(near)),
            "First native sharp receipts disagree with the landmark values")
    require(np.all(central[24:47] == 255), "A central terminal measurement requires interpretation")
    grants = [int(rows(k)[1][22]) for k in near]
    require(grants[0] == 1 and all(g != 1 for g in grants[1:]), "The booked landmark panel differs")

    table = table_path.read_bytes()
    require(sha256(table).hexdigest() == TABLE_HASH, "Native detector table changed")
    probabilities = np.frombuffer(table, dtype="<f8", offset=NUMERIC_OFFSET,
                                  count=PROBABILITIES).reshape(120, 157, 24, 2)
    probe = held_stock_panel(target, rows, probabilities, run["base_seed"])
    peer, receiving_slot = probe["booked_peer_offset"], probe["booked_peer_receiving_slot"]
    require(peer != home and peer not in anchors, "Target field is booked to a calibration landmark")
    # Native coupled_run.cpp::sibling_slot fixes the held-stock destination
    # from the owner key before the ballot and terminal detector draws.
    sibling = (target & ~3) + (0 if target % 4 == 3 else 3)
    require(peer == sibling and sibling != home, "Named landmark has a different held-stock route")
    source = rows(target)[1]
    received = rows(peer)[1]
    chart = int(source[24])
    word_length = table[NUMERIC_OFFSET - 120 * 12 - 120 + chart]
    uniforms = {
        stream: (int(random_words(run["base_seed"], np.array([target], dtype=np.uint64), stream)[0]) >> 11) * 2**-53
        for stream in (34, 35, 36, 37, 50, 51)
    }
    field = probabilities[chart]
    copy_values = set()
    for trial in range(field.shape[0]):
        for analyzer in range(field.shape[1]):
            active, copy = prepared_rows(source, received, receiving_slot, trial, analyzer, word_length,
                                        field, uniforms)
            copy_values.add(int(copy[37 + receiving_slot]))
            if (trial, analyzer) == (source[29], source[30]):
                require(np.array_equal(active, source) and np.array_equal(copy, received),
                        "Registered landmark material assay was not reproduced")
            require(np.array_equal(active[JOURNAL_COLUMNS], source[JOURNAL_COLUMNS]) and
                    np.array_equal(copy[JOURNAL_COLUMNS], received[JOURNAL_COLUMNS]),
                    "An elevation intervention changed an input used by the central history kernel")
    original_analyzer = int(source[30])
    response = np.clip(field[:, original_analyzer, 1], 0, 1)
    # The released detector's matched draw can miss a probability contrast.
    # Select a fixed analyzer and two words from the calibration table alone,
    # then reuse each fresh terminal draw on the two booked receiver arms.
    corrected = np.clip(field[:, :, 1], 0, 1)
    analyzer = int(np.ptp(corrected, axis=0).argmax())
    p = corrected[:, analyzer]
    words = [int(p.argmin()), int(p.argmax())]
    cutoff = [ceil(float(p[t]) * 2**53) for t in words]
    probabilities_control = [cut / 2**53 for cut in cutoff]
    sample = 65_536
    seed = 20_261_202
    draws = np.random.Generator(np.random.PCG64(seed)).integers(0, 2**53, size=sample)
    click_counts = [int(np.count_nonzero(draws < cut)) for cut in cutoff]
    delta = probabilities_control[1] - probabilities_control[0]
    bound = sqrt(log(2 / 0.01) / (2 * sample))
    require(delta > 0 and abs((click_counts[1] - click_counts[0]) / sample - delta) < bound,
            "Booked-receiver control failed to reproduce the native probability contrast")
    return {
        "schema": "reciprocal-seam-v3.landmark-material-elevation.v1",
        "central_observer_offset": home, "landmarks_by_slot": list(near),
        "sharp_arrival_version_ingress_load": [list(receipts[k]) for k in near],
        "terminal_grant_status_by_landmark": grants,
        "central_terminal_detector_outcomes": 0,
        "target_held_stock_sibling_destination_before_ballot": sibling,
        "native_target_preparation_analyzer_settings_checked": field.shape[0] * field.shape[1],
        "booked_peer_copy_bytes_across_all_settings_on_original_draws": sorted(copy_values),
        "native_target_draw_at_booked_peer": probe,
        "fresh_terminal_detector_control_at_booked_peer": {
            "analyzer": analyzer, "trials_selected_from_calibration": words,
            "corrected_click_probabilities": probabilities_control, "matched_draws_per_arm": sample,
            "detector_seed": seed, "corrected_click_counts": click_counts,
            "paired_contrast_99_percent_Hoeffding_halfwidth": bound,
        },
        "booked_peer_corrected_probability_range_at_original_analyzer": [float(response.min()), float(response.max())],
        "changed_journal_input_rows_across_all_settings": 0,
        "distinct_observer_0_material_rows_across_all_settings": 1,
        "observer_0_result": {
            "origin_count": run["origin_count"], "through_certified_version": run["last_exact_version"],
            "same_sharp_history_raw_sha256": run["raw_origin_rows_sha256"],
            "local_material_row_sha256": sha256(central.tobytes()).hexdigest(),
        },
        "native_response_table_sha256": TABLE_HASH, "journal_file_sha256": run["journal_file_sha256"],
        "scope": "Fixed grants on the registered carrier. All native updates for the named target's held-stock pulse and analyzer can modify only its row and the booked receiver's copy. The test checks every setting on the native draws against the journal inputs. The changed-bit fields and the draws never enter the journal or observer 0's local material row. A fresh paired terminal-detector cohort checks the range of probabilities at the booked receiver. These internal material responses supply no calibrated bearing at observer 0. Other primary preparations, propagation channels and directional instruments require separate tests.",
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("material", type=Path)
    cli.add_argument("tables", type=Path)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = audit(args.material, args.tables)
    if args.verify:
        require(result == json.loads((HERE / "elevation-field.json").read_text()), "Elevation result differs")
    else:
        print(json.dumps(result, indent=2))
