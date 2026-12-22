"""Regression checks for the controlled Accord preparation."""

import gzip
import json
from hashlib import sha256
import numpy as np
import pytest
from model.executable_model import carrier, validation
from .audit import HERE, PIN, independent, replay
from .runner import run, gates
from .memory import reduce


def receipt():
    raw = gzip.decompress((HERE / "observer0.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == PIN
    return json.loads(raw)


def test_settlement_and_reproducibility():
    receipt0 = receipt()
    board = carrier.federation(0)
    validation.registered_seam_digest(board, 0)
    payload = run(board, level=0, seed=receipt0["seed"], observer=0)
    assert payload == receipt0["result"]
    assert all(page["final"]["load"] == 1 for page in payload["delivered"])
    assert len(payload["delivered"]) == 20


def test_conditional_memory_and_complete_signs():
    K = gates()
    reference = independent()
    np.testing.assert_allclose(K, reference, atol=2e-12)
    assert np.linalg.svd(K, compute_uv=False).min() ** 2 > 0.31
    for j in (1, 2):
        M, err, one = reduce(K, j)
        assert err < 1e-11 and one > 0.1
        assert M[1, 0].sum() > M[1, 1].sum()
        assert M[:, 0, 1].sum() > 0


def test_shared_causal_replay_and_corruption():
    pages = receipt()["result"]["delivered"]
    K = independent()
    a = replay(pages, K, True)
    assert replay(pages, K, False) == a
    assert a["fixed_wrong"] == 10
    assert a["local"]["log_vs_reset"] < 0 < a["shared"]["log_vs_reset"]
    pages[0]["records"][0]["mark"][0] ^= 1
    with pytest.raises(AssertionError):
        replay(pages, K, False)
