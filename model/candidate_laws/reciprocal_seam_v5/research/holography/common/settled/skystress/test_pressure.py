import json
from fractions import Fraction as F
from pathlib import Path

import numpy as np
from model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.skystress import (
    pressure,
)


def test_turns():
    read = pressure.turns()
    a, b = map(np.array, read["turns"])
    assert read["visit_counts"] == [4, 12, 21, 19, 6, 0]
    # One turn leaves a current and a traceless shear. Both eliminate them.
    j = np.array([1, 1, -1])
    s = np.outer(j, j) - np.eye(3)
    assert np.array_equal(a @ j, j) and not np.array_equal(b @ j, j)
    assert np.array_equal(a @ s @ a.T, s) and not np.array_equal(b @ s @ b.T, s)
    assert np.array_equal(a @ b, np.diag([1, -1, -1]))


def test_apertures():
    saved = json.loads(Path(pressure.__file__).with_suffix(".json").read_text())
    data = pressure.control()
    assert (
        data["manifest"] == saved["manifest"]
        and data["rotations"] == saved["rotations"]
    )
    for i, (word, prob) in enumerate(
        zip(pressure.balls.WORDS, ("663/2048", "7/32", "15/128"), strict=True)
    ):
        rec = data["apertures"][i]
        assert (
            rec["word"] == word
            and rec["BD_to_D"] == prob == saved["apertures"][i]["BD_to_D"]
        )
        assert abs(rec["B_gain_after_extra_pulse"] - float(F(prob) / 2)) < 1e-12


def test_alternatives():
    assert pressure.check_ten(-1) == [1] * 10
    assert pressure.check_ten(0) == [1] + [F(25, 9)] * 6 + [9] * 3
    for n in (F(1, 4), F(1, 2), F(3, 4)):
        r2 = 1 - n * n
        # An isotropic solution with free rim load and a bounded anisotropic one.
        assert n * (1 + (-1 + 2 / n)) == 2
        pr = -1 + n * n
        pt = pr - 3 * r2 / 2
        assert -3 * n * n * r2 + 2 * n * n * (pr - pt) == 0
