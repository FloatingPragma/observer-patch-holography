"""Independent transfer amplitudes, calibrated native arms and full remote counts."""

import json

import numpy as np

from ...observer_metrology.field import __main__ as earlier
from ...observer_metrology.field import instrument as ring
from ...observer_metrology.field import live
from .__main__ import fields, polarization, run, tape


def contains(bounds, value):
    return bounds[0] <= value <= bounds[1]


def test_actual_native_generator_curvature_and_spatial_null():
    cells = json.loads(earlier.SOURCES.read_bytes())["cells"]
    words, _ = tape("")
    for r in (rec for rec in words if rec["detailed"]):
        cell = next(
            c for c in cells if (c["level"], c["root"], c["cell"]) == (r["level"], r["root"], r["cell"])
        )
        phases, _ = ring.material(cell, r["ports"])
        for lab in r["labs"]:
            for spin, idx in ((1, 0), (-1, 1)):
                exact = abs(np.mean(phases[:, idx] * (phases[:, idx] - 1) ** 2))
                obs = fields(lab, "native", False)[str(spin)]
                assert contains(obs["homogeneous_second_difference_99"], exact)
                assert contains(obs["winding_1_minus_0_one_word_99"], 0)
                # A new launch in the same measured material basis gives each
                # pure eigenphase the inverse of its very own clock rotation.
                np.testing.assert_allclose(
                    phases[:, idx] * phases[:, idx].conj(), np.ones(ring.N), atol=1e-13
                )
                corrected = fields(lab, "native", True)[str(spin)]
                assert contains(corrected["homogeneous_second_difference_99"], 0)
                assert contains(corrected["winding_1_minus_0_one_word_99"], 0)


def test_rank_and_phase_survive_only_in_their_own_preparations():
    raw, _ = tape("live_")
    for r in raw:
        for lab in r["labs"]:
            obs = polarization(lab)
            assert obs["far_tilt_determinant_99"][0] > 0
            for name in ("near", "coherent_far"):
                for axis, value in (("XX_99", 1), ("XY_99", -1)):
                    assert contains(obs["phase_contrasts"][name][axis], value)
            for name in ("native_far", "measured_then_exchanged"):
                for interval in obs["phase_contrasts"][name].values():
                    assert contains(interval, 0)
                    assert max(map(abs, interval)) < 1.5e-5
            for mode in ("near", "native_far", "coherent_far", "measured_then_exchanged"):
                for phase in live.PHASES:
                    for bank in lab["phase"][phase][mode].values():
                        assert np.asarray(bank).sum() == live.STARTS


def test_equal_time_and_winding_controls_on_the_registered_pentagons():
    data = run()
    assert data["joint_count_failure_upper"] < 0.0051
    rows = data["summary"]
    assert len(rows) == 4
    assert {tuple(r["ports"]) for r in rows} == {(1, 5, 4, 3, 8), (2, 3, 8, 7, 10)}
    for row in rows:
        for spin in ("1", "-1"):
            native, changed, coherent, gap = [
                row["arms"][key][spin]
                for key in ("native", "native_clock_corrected", "compensated_guide", "gapped_guide")
            ]
            assert native["homogeneous_second_difference_99"][0] > 0.52
            assert contains(changed["homogeneous_second_difference_99"], 0)
            assert contains(coherent["homogeneous_second_difference_99"], 0)
            assert gap["homogeneous_second_difference_99"][0] > 0.037
            for branch in (native, changed, coherent, gap):
                assert contains(branch["initial_spatial_tag_difference_99"], 2 * np.sin(np.pi / 5))
            assert contains(coherent["winding_1_minus_0_one_word_99"], 2 * np.sin(np.pi / 5))
