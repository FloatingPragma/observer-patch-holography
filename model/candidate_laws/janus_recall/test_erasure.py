"""Check both sides of the erasure claim from independent product trajectories."""

from itertools import combinations
import numpy as np
import pytest
from . import trial, reader, erasure
import json


@pytest.mark.parametrize("level", [0, 1])
def test_hidden_station(level):
    receipt = trial.erased(level)
    assert (
        receipt
        == json.loads(trial.RECORD.read_text(encoding="utf-8"))["erased" + str(level)]
    )
    scores = receipt["scores"]
    assert all(
        scores[k] == 0
        for k in ("contact_miss", "later_miss", "sender", "receiver", "transfer")
    )
    n = receipt["count"]
    assert scores["later_active"] > 0 and scores["control"] > 0
    assert scores["two_absent"] == n * (n - 1) // 2


def test_all_four_home_graphs():
    edges = list(combinations(range(4), 2))
    for graph in range(64):
        near = [[] for _ in range(4)]
        for i, (a, b) in enumerate(edges):
            if (graph >> i) & 1:
                near[a].append(b)
                near[b].append(a)
        # Complementing the opening changes no contact type.
        for u in range(8):
            panel = np.stack(
                [trial.bits(reader.predict(near, u, 1 << h, 7), 4) for h in range(4)],
                axis=1,
            )
            fast, slow = erasure.decode(*panel[:2, :3, :3])
            predicted = erasure.forecast(fast, slow, np.eye(4, dtype=np.uint8), 7)
            assert np.array_equal(panel, predicted)
            for i, (a, b) in enumerate(edges):
                expected = (graph >> i) & 1
                stored = (u >> a ^ u >> b) & 1
                assert (fast[a, b], slow[a, b]) == (
                    expected * (1 - stored),
                    expected * stored,
                )


def test_refuse_inconsistent_input():
    with pytest.raises(ValueError):
        erasure.complete(np.array([[0, 1], [0, 0]]))
    with pytest.raises(ValueError):
        erasure.complete(np.array([[2]]))
    with pytest.raises(ValueError):
        erasure.decode(np.array([[1]]), np.eye(2))
    with pytest.raises(ValueError):
        erasure.decode(np.array([[0]]), np.array([[1]]))
