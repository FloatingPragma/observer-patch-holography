"""Exact load-level check with an adaptive first tie and a held public detector."""

import json
import os
from collections import Counter
from itertools import product
from pathlib import Path

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam_v5.research.holography.receivers.audit.loads import (
    detect,
)


def test_adaptive_selection_balance():
    edges = [(6, 2), (6, 4), (0, 2), (1, 4), (0, 3), (1, 5)]
    states = Counter()
    used = set()
    # Each possible private tape once. A bit is ignored on a quiet or strict contact.
    for bits in product([0, 1], repeat=len(edges)):
        word = [0, 2, 1, 1, 1, 1, 0]
        order = [[] for _ in word]
        graph = np.full((7, 3), -1)
        incoming = np.full((7, 3, 2), -1)
        for (a, b), x in zip(edges, bits, strict=True):
            for u, v in ((a, b), (b, a)):
                s = len(order[u])
                graph[u, s] = v
                order[u].append(s)
                incoming[u, s] = word[u], word[v]
            if abs(word[a] - word[b]) == 2:
                word[a] = word[b] = 1
            elif x:
                word[a], word[b] = word[b], word[a]
        found = detect.detect(graph, order, incoming)
        assert [z["centre"] for z in found] == [0, 1]
        assert found[0]["reader"] == 2 and found[0]["exchanged"] == bits[0]
        assert found[1]["exchanged"] == bits[3 if bits[0] else 1]
        used.add(found[1]["other"])
        states[tuple(z["exchanged"] for z in found)] += 1
    assert used == {1, 6} and sorted(states.values()) == [16] * 4


def test_counts_and_control():
    result = json.loads((detect.HERE / "result.json").read_text())
    levels = result["levels"]
    assert all(
        z["selected"] == z["distinct_ties"] == z["stay"] + z["exchange"] for z in levels
    )
    assert sum(z["selected"] for z in levels) == 551
    assert sum(z["terminal_wrong_bit"] for z in levels) == 171
    assert sum(z["terminal_impossible"] for z in levels) == 11


@pytest.mark.skipif(
    "OPH_V5_OBSERVATIONS" not in os.environ, reason="needs mounted v5 release"
)
def test_manifest():
    data = detect.archive(Path(os.environ["OPH_V5_OBSERVATIONS"]))
    assert (
        json.dumps(data, indent=2) + "\n" == (detect.HERE / "result.json").read_text()
    )
