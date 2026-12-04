"""Controls for signed transport and the choice of a spectral reference."""

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.receipts import matches
from model.candidate_laws.reciprocal_seam.openwave.row_30 import matter_transport as study


def test_band_mirror_and_flat_sector_preserve_the_launch_loads():
    size = 48
    plus, _, _ = study.packet(size, 0, 1)
    minus, _, _ = study.packet(size, 0, -1)
    np.testing.assert_allclose(plus[::2], minus[::2], atol=1e-14)
    np.testing.assert_allclose(plus[1::2], -minus[1::2], atol=1e-14)
    assert abs(np.vdot(plus, minus)) < 1e-12
    flat, _, _ = study.packet(size, size // 2, 1)
    residual = study.material_generator(size) @ flat - (study.CARRIER + 0.5) * flat
    assert np.linalg.norm(residual) < 1e-11


def test_complete_position_records_and_parked_reference_exclusion():
    result = study.report()
    assert matches(study.OUT, result)
    packet = result["packet"]
    panels = packet["panels"]
    radius = packet["simultaneous_99_radius_upper"]
    for arm in panels.values():
        for read in arm:
            assert sum(read["strip_counts"]) == packet["issued_per_bank"]
            assert abs(read["measured_sine_position"] - read["predicted_sine_position"]) <= radius
    for name in ("ordinary", "flat"):
        assert abs(panels[name][0]["measured_sine_position"] - panels[name][-1]["measured_sine_position"]) < 2 * radius
    assert panels["upper"][-1]["measured_sine_position"] - radius > 0.7
    assert panels["lower"][-1]["measured_sine_position"] + radius < -0.7

    intervals = {(r["longitudinal_index"], r["band_sign"], r["reference"]): r["frequency_interval"]
                 for r in result["spectral_references"]["lines"]}
    # A positive-rest-frequency shell with real speed cannot decrease at nonzero momentum.
    assert 0 < intervals[8, -1, "parked"][1] < intervals[6, -1, "parked"][0]
    for j in (6, 8):
        minus = intervals[j, -1, "active_valley"]
        plus = intervals[j, 1, "active_valley"]
        assert max(-minus[1], plus[0]) < min(-minus[0], plus[1])
