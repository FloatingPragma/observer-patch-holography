from itertools import product

import numpy as np
import pytest
from scipy.stats import binom

from . import certificate, network, reader, run


def test_unlabelled_frequency_and_order():
    data = reader.records()
    for (w, site), row in zip(product((16, 32), run.SITES), data, strict=True):
        assert float(certificate.certify(w, site)) < (0.002 if w == 16 else 0.034)
        assert len(row["prep"]["strict"]) == 10
        assert len(row["prep"]["offers"]) == 16
        assert len(row["digests"]) == len(run.STOPS)
        intervals = reader.invert(
            row["reports"], run.STOPS, 0.002 if w == 16 else 0.034
        )
        assert len(intervals) == 1
        lo, hi = intervals[0]
        angle, _, _ = network.response(w, site)
        assert lo < angle < hi
    bands = reader.compare(data)
    assert np.all(bands[:, 1:, 0] > bands[:, :-1, 1])
    for measured in (bands, 2 * np.sin(bands / 2)):
        ratios = reader.ratios(measured)
        assert 1 < ratios[0, 0] < ratios[0, 1] < ratios[1, 0] < ratios[1, 1]


def test_network_predicts_all_projection_counts():
    for (w, site), row in zip(
        product((16, 32), run.SITES), reader.records(), strict=True
    ):
        angles, weights = network.spectrum(w, site)
        assert np.isclose(weights.sum(), 1, atol=1e-13, rtol=0)
        exact = np.sin(np.outer(run.STOPS, angles)) ** 2 @ weights
        counts = np.array(row["reports"]).sum(axis=0)
        assert (counts.sum(axis=1) == run.SHOTS).all()
        assert np.min(binom.cdf(counts[:, 1], run.SHOTS, exact)) >= reader.TAIL
        assert np.min(binom.sf(counts[:, 1] - 1, run.SHOTS, exact)) >= reader.TAIL
        angle, static, correction = network.response(w, site)
        assert abs(angles[0] - angle) < 1e-13
        assert correction > static > 0


def test_aliases_and_initial_reading():
    assert len(reader.invert([[[10000, 0]]], [6], 0.034)) == 4
    with pytest.raises(ValueError):
        reader.invert([[[10000, 1]]], [0], 0.002)


def test_spectral_payment_no_address_or_class_label():
    certificate.all_pairs()
    for i, row in enumerate(reader.records()):
        lo, hi = reader.payment(row["reports"])
        assert np.ceil(lo) == np.floor(hi) == (16 if i < 5 else 32)
        assert hi - lo < 0.43
