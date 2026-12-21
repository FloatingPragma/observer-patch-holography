"""Replay the exact prepared detector rays after verifying their calculation."""

import gzip
import json
from unittest.mock import patch

import numpy as np
import pytest

from model.candidate_laws.unison_latch.light.reciprocal import collect, predict
from model.candidate_laws.unison_loom import archive_math


@pytest.fixture(scope="module")
def collect_archive_replay(latch_archive_replay):
    if archive_math.current.get() is None:
        yield
        return

    calculated = predict.settings()
    header = json.loads(gzip.decompress(collect.BOOK.read_bytes()))
    offsets = []
    start = 0
    for row in header["cases"]:
        if row["step"] == 0:
            assert row["setting"] == len(offsets)
            offsets.append(start)
        start += row["info"]["passes"]
    with np.load(collect.DATA, allow_pickle=False) as archive:
        prepared = archive["view"][offsets][:, collect.SITES]
    np.testing.assert_allclose(calculated, prepared, atol=1e-12, rtol=0)
    # Use the exact calibrated input for bytewise replay. The independent
    # calculation above still verifies each detector ray.
    with patch.object(predict, "settings", lambda: prepared.copy()):
        yield
