"""Check both receiver gates, the source reconstruction and both time axes."""

import numpy as np

from . import audit, spectrum, weigh


def test_all_released_branches():
    audit.verify_records()
    audit.verify_branches()


def test_clock_intervals_and_transfer():
    report = weigh.verify()
    face, load = (report["estimates"][k] for k in ("face", "load"))
    assert 0 < face["lower"] < 1 < face["upper"] < 2
    assert load["lower"] == 0 and load["upper"] > 2
    for h in weigh.RESERVED:
        for gate in range(2):
            record = report["reserved"][f"{gate}-{h}"]
            for field in ("unit", "predicted_by_face"):
                assert (record[field]["probabilities"][0] > 1 / 3) == bool(gate)
            np.testing.assert_allclose(record["blank"]["probabilities"], 1 / 3)


def test_balance_on_two_clocks():
    for gate in range(2):
        data = spectrum.kernel(gate)
        flat = spectrum.kernel(gate, 0.0)
        np.testing.assert_allclose([flat["near"], flat["far"]], 0.05)
        if gate:
            assert data["near"] > 0.07 and data["far"] < 0.046
        else:
            np.testing.assert_allclose([data["near"], data["far"]], 0.05)
