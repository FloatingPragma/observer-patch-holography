"""A second instrument for path volumes and the forgotten-stop test."""

import json

import numpy as np
import pytest

from . import axis_charge as q


def test_shortcut_and_seven_independent_directions():
    check = q.generate()
    main = json.loads((q.w.HERE / "axis_volume.json").read_bytes())
    archived = json.loads((q.w.HERE / "axis_charge.json").read_bytes())
    assert check["source"] == archived["source"] == main["source"]
    assert check["transposition_multiplicities"] == [1, 5, 9, 5]
    assert check["cadence_control"]["max_block_error"] < 1e-13
    assert check["cadence_control"]["skipped_stop_probability_spread"] > 0.28
    for i, panel in enumerate(check["panels"]):
        early = panel["early_survey"]
        assert early["visits"] == [1, 2, 3, 4, 5, 6, 7, 9]
        assert early["local_writes"][-1] == (25, 27)[i]
        assert early["rank_132"]["total_residual_billionths"] < 1_500_000
        assert early["largest_position_bias_trillionths"] < 25_000_000
        assert panel["rank_132"]["total_residual_billionths"] < 200000
        assert max(panel["position_bias_trillionths"]) < 3_000_000
        assert panel["max_sample_position_allowance"] < 0.00013
        for key, test in panel["forecasts"].items():
            np.testing.assert_allclose(
                early["normalized_volumes"][key],
                test["normalized_volumes"],
                rtol=0,
                atol=1e-8,
            )
            assert test["path_tv"] < 1e-9
            assert test["sample_path_tv"] < 2e-5
            for truth in (
                main["panels"][i]["predictions"][key]["rates"],
                archived["panels"][i]["forecasts"][key]["normalized_volumes"],
            ):
                np.testing.assert_allclose(
                    test["normalized_volumes"], truth, rtol=0, atol=1e-9
                )
        skipped = panel["skipped_return_control"]
        assert skipped["measure_60_then_forget"] == pytest.approx(0.312503728, abs=1e-8)
        pos, neg = skipped["omit_60"]
        assert pos["at_seven"] == pytest.approx(neg["at_seven"], abs=1e-9)
        assert pos["direct"] - neg["direct"] > 0.0045
        for test in (pos, neg):
            for reader in ("binary", "trits"):
                assert test[reader] == pytest.approx(test["direct"], abs=1e-9)


def test_transition_without_word_inversion():
    p = q.transition()
    np.testing.assert_allclose(p.sum(1), np.ones(7), rtol=0, atol=1e-14)
    conditional = np.asarray(
        json.loads((q.w.HERE / "axis_charge.json").read_bytes())[
            "four_readings_given_position_at_57"
        ]
    )
    law = q.f.path_effects()
    actual = q.v.masks(q.b.ruler(json.loads(q.b.INPUT.read_bytes()), 0))
    np.testing.assert_allclose(
        np.einsum("sn,nij->sij", actual, law),
        np.einsum("ks,kij->sij", conditional, q.b.charge_stops()[-5]),
        rtol=0,
        atol=1e-12,
    )
