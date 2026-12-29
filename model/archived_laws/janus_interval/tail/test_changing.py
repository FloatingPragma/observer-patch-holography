"""Cross-check using explicit path counts and ranks on both charts."""

from itertools import combinations
import json

import pytest

from ...janus_carry.trial import neighbours
from .. import search
from . import changing, tomography
from .test_tail import counts


def rank(vectors):
    basis = {}
    for value in vectors:
        while value:
            pivot = value & -value
            if pivot not in basis:
                basis[pivot] = value
                break
            value ^= basis[pivot]
    return len(basis)


def test_pairs():
    for level, target in enumerate((100, 1260)):
        near = neighbours(level)
        rows = search.responses(near, 1)[0]
        r = rank(rows)
        visible = []
        for h in range(len(near)):
            d, w = counts(near, h)
            assert tomography.cone(near, h) == (d, [v % 2 for v in w])
            visible.append({i for i in range(len(near)) if d[i] <= (2, 8)[level] and w[i] % 2})
            assert rank(rows[i] for i in visible[h]) < r
        assert sum(rank(rows[i] for i in a | b) == r
                   for a, b in combinations(visible, 2)) == target
        assert tomography.complete(near, {0: 1}, {}) is None
        with pytest.raises(ValueError, match="Conflicting"):
            tomography.complete(near, {0: 0}, {0: 1})


def test_changing():
    data = changing.collect()
    assert data == json.loads(changing.RECORD.read_text(encoding="utf-8"))
    for level, panel in enumerate(data):
        assert panel["count"] == (45, 167)[level]
        assert panel["local"]["omit_misses"] > 0
        for key in ("free", "held"):
            stats = panel[key]
            assert stats["new_products"] == stats["new_questions"] == 0
            assert min(stats["immediate_products"], stats["immediate_questions"],
                       stats["frozen_misses"]) > 0
