import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_02.field_impulse.measure import (
    HERE,
    DetectorSampler,
)


def test_changed_detector_probabilities_fail_before_sampling():
    with np.load(HERE / "detector-probabilities.npz", allow_pickle=False) as banks:
        measured = banks["bank_0"]
    changed = measured.copy()
    changed[measured.argmax()] -= 1e-8
    changed[measured.argmin()] += 1e-8
    sampler = DetectorSampler(np.random.default_rng(0), {"bank_0": changed})
    with pytest.raises(ValueError, match="bank_0: detector probability variation"):
        sampler.multinomial(100, measured)
