"""Open the key only to check accuracy and withheld signs."""

import numpy as np
import pytest

from . import seam_home as home
from . import seam_home_signs as signs
from .test_motion import same, saved
from .test_seam_count import key


def test_replay_and_blind_forecasts():
    raw, old = signs.make(), saved("seam_home_signs")
    for home_name, panel in raw["readings"].items():
        for now, saved_row in zip(panel, old["readings"][home_name], strict=True):
            # Integrating the planar legs can shift the last bits before sampling.
            assert (
                np.max(abs(np.array(now.pop("plus")) - saved_row.pop("plus")))
                / raw["shots"]
                < 2e-10
            )
    assert raw == old
    raw = saved("seam_home")
    same(raw, home.make())
    assert raw["consensus"]["max_velocity_gap"] < 3.2e-5
    x, v, _ = key()
    for name, data in raw["teams"].items():
        for title, want in [("initial_offsets", x), ("velocities", v)]:
            actual = np.array(data[title])
            if name == "R":
                actual[:, 0] *= -1
            assert np.max(np.linalg.norm(actual - want, axis=1)) <= data["error_norm"]
        out = raw["held_detector"][name]
        assert out["comparisons"] == 252 and out["max_abs_error"] < 3.56e-5
        assert out["wrong_normal_rejected"] >= 120


def test_held_counts_detect_wrong_fourth():
    data = saved("seam_home_signs")
    counts = saved("seam_count_source")
    for k, records in data["readings"].items():
        for z in records:
            if z["power"] == 4:
                z["plus"] = [data["shots"] - i for i in z["plus"]]
        pred = home.infer(k, records, data["shots"], saved("seam_ranges"))
        with pytest.raises(ValueError, match="position detector"):
            home.score(k, pred, counts["panels"][k], counts["shots"])


def test_kernel_and_singular_control():
    for t in (0, 0.5, 2, 3.5):
        for x, y in ((0, 0), (1, 0), (0, 1), (3.25, 0), (2.25, 0), (3.25, 1)):
            for i, z in enumerate(signs.means(t, x, y)):
                k, _ = home.coefficient(t, x, y, i, 0, 0)
                assert max(abs(k - 2 * np.r_[z.real, -z.imag])) < 2e-10
    assert np.max(abs(signs.means(0.5, 0, 0)[0, 3])) == 0
    assert (
        np.linalg.matrix_rank(
            np.array(
                [
                    home.coefficient(t, x, y, 0, 0, 0)[0]
                    for x, y in ((0, 0), (1, 0), (0, 1))
                    for t in (0, 0.5)
                ]
            )
        )
        == 6
    )
