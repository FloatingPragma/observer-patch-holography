from itertools import combinations

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_26.neutral_composite_release.translation import (
    forecast,
    translation_scores,
)


def test_translation_identity_on_every_weak_placement_and_oriented_edge():
    words = np.ones((28, 8), dtype=int)
    for row, weak in zip(words, combinations(range(8), 2), strict=True):
        row[list(weak)] = -3
    fields = [*np.eye(10, dtype=int), np.arange(-5, 5), np.ones(10, dtype=int)]
    for field in fields:
        assert np.array_equal(translation_scores(words, field, 1), -2 * (words @ field[:8]))


def test_aperture_forecast_respects_reflection_and_uses_charge_units():
    # In this symmetric neutral word the two middle holders each carry -e.
    # A positive background third on either crossed edge costs +1/3 exchange.
    cuts = {"6": -2 / 3, "4": -4 / 3, "2": -2}
    cuts = {k: {"interval_millionths": [np.floor(v * 1e6), np.ceil(v * 1e6)]}
            for k, v in cuts.items()}
    for index in (3, 4):
        mask = np.eye(10, dtype=int)[index]
        lo, hi = forecast(mask, cuts)
        assert lo <= 1e6 / 3 <= hi and hi - lo <= 2
    assert forecast(np.ones(10, dtype=int), cuts) == [0, 0]
