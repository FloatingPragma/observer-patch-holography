"""Analytic bridge probabilities and closure of the three readings."""

import json
from math import hypot, pi, sin
from pathlib import Path

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.electric import flux_after
from model.candidate_laws.reciprocal_seam_v4.dynamics import Sector
from model.candidate_laws.reciprocal_seam_v4.openwave.calibration import store
from model.candidate_laws.reciprocal_seam_v4.runner import check


def test_weak_store():
    data = store.read()
    check(data, json.loads(Path(store.__file__).with_suffix(".json").read_text()))
    for row in data["trials"]:
        f = row["f"]
        expected = (2 * f + 3) / 36
        for name in ("registered", "local", "portable", "quartic"):
            r = row[name]
            electric = expected + (
                ((f + 3) ** 4 - f**4) / 10000 if name == "quartic" else 0
            )
            offset = 1 / 18 if name == "local" else 0
            for key, gap in (
                ("swap", electric + offset),
                ("lower", electric),
                ("upper", offset),
            ):
                g = pi / 4
                w = hypot(g, gap / 2)
                p = (g * sin(w) / w) ** 2
                np.testing.assert_allclose(
                    [r[key]["transfer"], r[key]["odd"], r[key]["gap"], r["indirect"]],
                    [p, (1 - gap * p / g) / 2, gap, offset],
                    atol=1e-13,
                    rtol=0,
                )
    for name, r in data["held_colour"].items():
        np.testing.assert_allclose(
            r["observed"] - r["predicted"],
            0.0312 if name == "quartic" else 0,
            rtol=0,
            atol=1e-13,
        )


def test_reverse_and_gauss():
    for f in (-1, 0, 3):
        s = Sector(((0, 16),), {0: 4, 16: 5}, (f + 3,))
        np.testing.assert_allclose(
            store.observe(s)["gap"], -(2 * f + 3) / 36, rtol=0, atol=1e-13
        )
        assert flux_after(5, 4, 4, 5, f) == f + 3
        with pytest.raises(ValueError, match="conserve total"):
            flux_after(5, 4, 4, 4, f)
