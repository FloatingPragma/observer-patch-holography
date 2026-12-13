"""Reproduce the launch inference including a held ninth and both source signs."""

from pathlib import Path
import json
from math import comb, log

import numpy as np
import pytest

from ...runner import check
from . import reader as r

SAVED = json.loads(Path(r.__file__).with_suffix(".json").read_bytes())
BANK = np.array(SAVED["frequencies_times_1e10"], dtype=np.int64)


def test_reproduction():
    check(r.read(), SAVED)


def test_incomplete_controls():
    assert 1 + 7 + comb(7, 2) < 36 <= 1 + 8 + comb(8, 2)
    for aperture in (r.SELECT[:7], r.SELECT):
        mat = r.merge(aperture) @ BANK
        if len(aperture) == 8:
            # Copying the launch column kills all off-diagonal inputs.
            mat[:, 6:] = np.column_stack(
                [
                    (mat[:, i] + mat[:, j]) // 2
                    for i, j in r.combinations(range(6), 2)
                    for _ in (1, 2)
                ]
            )
        with pytest.raises(ValueError):
            r.rank_check(mat, 1500000, 10**8)
    with pytest.raises(ValueError):
        r.verify_all(BANK[:-1])


def test_predict_other_inputs_and_ninth_holder():
    raw = BANK / r.PREC
    a = r.merge(r.SELECT) @ raw
    wt = np.array(SAVED["weights_times_1e10"]) / r.PREC
    assert (wt.max() - wt.min()) ** 2 * log(400) / (2 * 10**-10) < 258000000
    # Count 12, holder 3 is outside the inference aperture.
    margin = np.array([3 in pair for pair in r.PAIRS]) @ raw
    dual = margin @ np.linalg.pinv(a)
    assert np.linalg.norm(dual, 1) < 10.67
    np.testing.assert_allclose(dual @ a, margin, atol=1e-12, rtol=0)
    for case, goal in zip(SAVED["cases"], (0.059661568, 0.059396960), strict=True):
        assert abs(dual @ case["reports"] - goal) < 1e-8

    target = json.loads(Path(r.e.__file__).with_suffix(".json").read_bytes())[
        "release"
    ][-1]
    x = r.e.decode(target["fragment_block"])
    # Entire operator via an independent linear solve in an overcomplete
    # complex coordinate system. Project to Hermitian before checking error.
    b = r.probes()
    designs = (b.conj()[:, :, None] * b[:, None, :]).reshape(36, 36)
    effect = np.linalg.solve(designs, wt @ a).reshape(6, 6)
    assert np.linalg.norm(effect - x.conj().T @ x, 2) < 4e-9
    # Dropping or refusing a failed readout would alter the histogram.
    assert all(
        min(c["reports"]) > 0 and abs(sum(c["reports"]) - 1) < 1e-12
        for c in SAVED["cases"]
    )
