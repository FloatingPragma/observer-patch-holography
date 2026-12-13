"""Cross-check receiver contrast projection and detect a planted common meter."""

import json
from pathlib import Path
from itertools import combinations
import numpy as np
import pytest

from ...runner import check
from . import prices as p


def test_replay():
    record = p.read()
    check(record, json.loads(Path(p.__file__).with_suffix(".json").read_bytes()))
    expected = record["minimum_contrast"]
    assert expected["free"] > 1 / 24000
    assert expected["common_electric"] > 0.00135
    assert expected["common_electric_and_signs_only"] > 0.0153


def test_orthogonal_settings():
    # All 35 directions must be trace-free contrasts of orthogonal inputs,
    # including the sign convention of the quarter turns.
    rng = np.random.default_rng(887)
    h = rng.normal(size=(6, 6)) + 1j * rng.normal(size=(6, 6))
    h += h.conj().T.copy()
    q = np.diag(h).real
    target = [*(q[1:] - q[0])]
    for i, j in combinations(range(6), 2):
        target.extend((2 * h[i, j].real, -2 * h[i, j].imag))
    np.testing.assert_allclose(
        p.orthogonal() @ p.r.work.measure(h[None])[0], target, atol=1e-12
    )


def test_broken_price_and_copied_class():
    s = json.loads(Path(p.r.work.__file__).with_suffix(".json").read_bytes())
    bank = np.array(s["changes_times_1e10"], dtype=np.int64)
    bank[:, 1] = bank[:, 2] + np.repeat([10**9, -(10**8)], 36)
    with pytest.raises(ValueError):
        p.certify(bank)
    with pytest.raises(ValueError):
        p.certify(bank[:36])
    # On a uniform coherent input, marking each basis column reproduces
    # the reduced mixture. It passes the first seven tests but fails the last.
    marked = np.eye(6) / np.sqrt(6)
    assert abs(p.r.copy_odd(marked, marked) - 5 / 12) < 1e-14
