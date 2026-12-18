"""Independent finite checks of the signed fluctuation decoder."""
from itertools import product
import json

import numpy as np
import pytest

from model.candidate_laws.unison.round_screen import latitude
from model.candidate_laws.unison.round_screen.spectra import fluctuation as f


def test_distinct_block_identity():
    x = np.random.default_rng(91821).normal(0.8, 1.7, (11, 5))
    assert x.min() < 0
    v, _, _ = f._products(x, x, x*0)
    readers = f._readers()
    ref = latitude.compare(x, np.arange(5)+0.5)
    for key in ("alpha", "beta", "adjacent"):
        np.testing.assert_allclose(readers[key]@v, ref["delta" if key == "adjacent" else key],
                                   rtol=1e-11, atol=1e-11)
    np.testing.assert_allclose(readers["same"].sum(axis=1), np.arange(1, 6))
    np.testing.assert_allclose(readers["reflected"].sum(axis=1), [1, 1, 0, -1, -1], atol=1e-13)
    # No repeated block in either a square or a fourth power.
    x[1:] = 0
    v = f._products(x, x, x*0)[0]
    np.testing.assert_array_equal(readers["same"]@v, np.zeros(5))


def test_exact_heterogeneous_error():
    # Only two bands fluctuate. Enumerate all 256 outcomes to test the
    # cross-line covariance as well as variances, including shared blocks.
    mu = np.arange(20, dtype=float).reshape(4, 5)/12
    sd = np.zeros_like(mu)
    sd[:, :2] = np.array([0.3, 1.7])
    _, target, cov = f._products(mu, mu, sd**2)
    words = []
    for bits in product((-1, 1), repeat=8):
        x = mu.copy()
        x[:, :2] += np.reshape(bits, (4, 2))*sd[:, :2]
        words.append(f._products(x, mu, sd**2)[0])
    np.testing.assert_allclose(np.mean(words, axis=0), target, atol=1e-13)
    np.testing.assert_allclose(np.cov(words, rowvar=False, bias=True), cov, atol=1e-13)


def test_saved_result_and_scope():
    saved = json.loads(f.OUTPUT.read_text())
    rows = saved["inputs"]
    assert len(rows) == 20
    a, b = f.audit(rows)["levels"]
    assert a["blocks"] < b["blocks"]
    for level, ref in zip((a, b), saved["levels"], strict=True):
        assert min(level["negative_blocks"]) >= 0
        assert sum(level["negative_blocks"]) > 0
        for k in ("same", "odd", "elementary", "adjacent"):
            for col in level[k]:
                np.testing.assert_allclose(level[k][col], ref[k][col], atol=1e-10)
    with pytest.raises(ValueError, match="different"):
        f.evaluate(rows[-5:])
    with pytest.raises(ValueError, match="duplicate"):
        f.evaluate([rows[-1], rows[-1]])
