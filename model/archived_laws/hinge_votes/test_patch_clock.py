"""Audit pooled reports, coincidences and the two entropy responses."""

from collections import Counter
from itertools import product
import json
from pathlib import Path

import numpy as np
import pytest
from flint import fmpq as Q

from ..hinge import law
from ..hinge.screen import Screen
from . import correction, kernel, patch_clock


def test_replay():
    got = patch_clock.survey()
    if got != json.loads(Path(__file__).with_name("patch_clock.json").read_text()):
        pytest.fail("Changed patch answers or entropy response")
    assert got["conditional_reports"] == got["with_signs"] == 2**9
    assert got["unseen_bits"] == 12
    assert got["second_reports"] == got["second_reports_48"] == 427
    assert got["slopes_bits"] == ["1/4", "0"]


def test_count_swaps():
    # Different calculation using just the graph of exterior corners.
    s = Screen(0)
    labels = correction.labels(s)
    assert s.across[1, 0] == 3 and labels[1, 2, 0] == 6
    edges = [
        tuple(
            int(labels[h, (k + 2) % 3, k]) for k, g in enumerate(s.across[h]) if g != 0
        )
        for h in s.across[0]
    ]
    assert edges == [(6, 7), (7, 8), (8, 6)]
    swaps = Counter()
    losses = Counter()
    for marks in product((0, 1), repeat=3):
        q = dict(zip((6, 7, 8), marks, strict=True))
        for signs in product((0, 1), repeat=6):
            pairs = zip(signs[::2], signs[1::2], strict=True)
            n = sum(
                q[u] == q[v] == 0 and a != b
                for (u, v), (a, b) in zip(edges, pairs, strict=True)
            )
            swaps[n] += 1
            losses[q[6]] += n
    assert swaps == {0: 360, 1: 120, 2: 24, 3: 8}
    assert losses == {0: 160, 1: 32}


def test_one_peer_identifies_all_but_one_swap():
    # The returned vector has a common offset and two possible extra entries.
    rows = {}
    for u, v in product((0, 1), repeat=2):
        s = 1 + Q(u + v, 12)
        for a, b in product((-1, 1), repeat=2):
            r = -2 + 2 * (a + b)
            reply = tuple(
                2 + 2 * x / (3 + 2 * s * s) for x in (r, r + u * a, r + v * b)
            )
            rows.setdefault(reply, []).append((u, v, a, b))
    assert len(rows) == 15
    assert [group for group in rows.values() if len(group) > 1] == [
        [(0, 0, -1, 1), (0, 0, 1, -1)]
    ]


@pytest.mark.parametrize("level", [0, 1, 2])
def test_forecast_uses_only_delivered_first_reports(level):
    s = Screen(level)
    run = kernel.independent(s, law.opening(s, 14130440 + level), 0, None)
    first = next(run)[:, :, :3].copy()
    second = next(run)[:, :, :3]
    for home in range(s.n_homes):
        peers = {j: first[j] for j in s.across[home]}
        assert np.array_equal(patch_clock.predict(s, home, peers), second[home])


def test_impossible_first():
    with pytest.raises(ValueError, match="impossible"):
        patch_clock.classes(1, [2, 4, 0])
    with pytest.raises(ValueError, match="magnitude"):
        patch_clock.pack(np.array([1]))
