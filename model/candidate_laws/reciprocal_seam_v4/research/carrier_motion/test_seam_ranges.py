"""Independent spectral comparison and blind position and delay controls."""

import copy
from itertools import combinations
from math import sqrt

import numpy as np
import pytest

from . import seam_ranges as fit
from . import seam_ranges_source as source
from .test_motion import same, saved


def test_surface_spectra_and_oracle():
    data = saved("seam_ranges_source")
    assert source.make() == data
    assert source.audit_source(data) < 6e-11
    same(saved("seam_ranges"), fit.make())


def test_blind_agreement_and_planar_exclusion():
    data = saved("seam_ranges_source")
    reports = saved("seam_ranges")["reports"]
    for home in fit.TREES:
        blind = copy.deepcopy(data)
        for p in ("XY", "YX", "XYflip"):
            del blind["scans"][p]
        out = fit.fit(blind, home)
        box = reports[home]
        assert box["six_times_tetrahedron_volume"][0] > 4.56
        assert box["extra_component_upper"] < 0.091
        assert box["cosine_upper"] < -0.994
        assert (
            box["two_held_predictions"][0][1] + 0.132
            < box["two_held_predictions"][1][0]
        )
        # Open the planar layout and settings only for the independent comparison.
        for name, (i, j, z, t) in source.CONFIG.items():
            lead = out["clock"][name]
            assert lead.lo <= (t - source.CONFIG[home][-1]) / 128 <= lead.hi
            x = (13 / 4) * (i + j / 2)
            if home == "R":
                x = 13 / 4 - x
            for b, f in zip(
                out["points"][name], (x, j * 13 * sqrt(3) / 8, abs(z)), strict=True
            ):
                assert b.lo <= f <= b.hi

    # A planar fit fails even if it changes all six of these lengths by .001.
    # Build the Gram independently from reciprocal time means.
    d = {}
    for a, b in combinations("LRSX", 2):
        q = (fit.scan(data, a + b) + fit.scan(data, b + a)) / fit.TWO
        d[a, b] = d[b, a] = float(q.hi + q.lo) / 2
    gram = np.array(
        [
            [
                (d["L", i] ** 2 + d["L", j] ** 2 - d.get((i, j), 0) ** 2) / 2
                for i in "RSX"
            ]
            for j in "RSX"
        ]
    )
    assert np.linalg.eigvalsh(gram)[0] > 4.5 * 0.001 * (12 + 0.001)


def test_ranging_controls():
    data = saved("seam_ranges_source")
    for home in fit.TREES:
        p = fit.fit(data, home)
        broken = copy.deepcopy(data)
        broken["scans"]["YX"] = broken["scans"]["XY"]
        with pytest.raises(ValueError):
            fit.judge(broken, home, p)
        broken = copy.deepcopy(data)
        broken["scans"]["XYflip"] = data["scans"]["XY"]
        with pytest.raises(ValueError):
            fit.judge(broken, home, p)
        # Omitting the clock conversion separates forward and reverse readings.
        assert not fit.scan(data, "XY").meets(fit.scan(data, "YX"))
