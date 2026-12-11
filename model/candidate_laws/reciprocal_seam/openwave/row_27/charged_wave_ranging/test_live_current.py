import json

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_27.charged_wave_ranging import (
    live_current,
)


def test_remote_integer_history_and_changed_field():
    receipt = json.loads(live_current.RECEIPT.read_bytes())
    for source in receipt["placements"]:
        references = np.array(source["reference_port_divisions"])
        kernels = references[:, :2, 1:] - references[:, :2, :1]
        kernels[:, :, 0] *= source["transfer_direction"]
        for name, bank in source["banks"].items():
            observed = np.array(bank["port_totals"])[:, :2]
            parked = np.array(bank["matched_parked_divisions"])[:, :2]
            result = live_current.decode_integer_inputs(kernels, observed - 1024 * parked, 1024)
            published = bank["audit"]["integer_decoder"]
            assert all(published[key] == value for key, value in result.items())
            if name == "uniform_changed_field":
                assert result["status"] == "excluded"
                assert len(result["bookings"]) == 1
            else:
                assert result["status"] == "unique_candidate"
                assert result["decoded_stock_and_loop"] == bank["disclosed_net_counts"]
                assert published["max_held_error_in_thirds"] <= published["max_held_radius_in_thirds"]


def test_coarse_counters_leave_counts_unresolved():
    kernel = np.array([[[1, 0], [0, 1]]])
    assert live_current.decode_integer_inputs(kernel, np.array([[0, 0]]), 10)["status"] == "unresolved"


def test_signed_current_does_not_determine_gross_transfers_on_a_mixed_bank():
    custody = live_current.custody_from_net([[2, 0], [0, 0]], 4, True)
    assert custody[0]["gross_min_and_max_step_two"] == [2, 2]
    assert custody[1] == {"at_10_after": 2, "gross_min_and_max_step_two": [0, 4]}
