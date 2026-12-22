"""Check which native measurements determine an upper-hand preparation."""

import numpy as np
import pytest

from . import polarization


def test_recover_detours_from_direct_arrivals():
    rows = polarization.recover()
    assert sum(r["train"] for r in rows) == 1829
    assert sum(r["test"] for r in rows) == 1243
    assert [r["observed"] for r in rows] == [68, 150, 125, 267]
    assert sum(r["gain"] for r in rows) == pytest.approx(58.954325, abs=1e-5)
    for r in rows:
        assert r["gain"] > 0
        assert np.all(abs(np.subtract(r["known"], r["fit"])) <= r["errors"])


def test_one_analyser_cannot_measure_the_whole_polarization():
    with pytest.raises(ValueError, match="independent"):
        polarization.fit([(0, False, 1, [1, 0, 0], 1)] * 20)
