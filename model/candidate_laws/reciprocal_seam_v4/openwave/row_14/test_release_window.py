"""Check the support and normalized three-holder response against the free solver."""

from itertools import combinations
import json

import numpy as np
import pytest

from ..row_13 import spread_bank
from . import release_window as ex


def test_meter_and_controls():
    answer = ex.receipt()
    assert answer == json.loads(ex.OUT.read_bytes())
    assert answer["reachable_pairs"] == 84 and answer["shorter_shared_patterns"] == 94
    assert answer["N"]["bank_loss"] == [0, 8, 24, 32]
    assert answer["P"]["bank_loss"] == [-7, -6, -4, -3, 2]
    a, b = (answer[side]["loss_and_internal"] for side in "NP")
    assert a["CCW-CWC"] == [0, 4] and b["WCC-WCC"] == [2, -2]
    assert min(d for _, d in a.values()) == 4 and max(d for _, d in b.values()) == -1
    # Both ends alone, and even the same isolated layout, can give the same -3.
    for weak in (-3, 0):
        assert ex.price("C.W...C", weak) - ex.price("..CCW..", weak) == -3
    assert ("..CCW..", "C.W...C") in ex.pairs()


@pytest.mark.parametrize("side,weak", [("N", -3), ("P", 0)])
def test_actual_weak_columns(side, weak):
    homes, slots = spread_bank.r.g.m.d.launch.n.chart()
    record = json.loads(ex.OUT.read_bytes())
    assert record["holders"] == [homes[351 + i] for i in ex.SITES]
    assert tuple(slots[351:357]) == ex.SLOTS
    w, old, new, v = spread_bank.flight(side, slots)
    assert old.tolist() == [ex.price(word, weak) for word in ex.STARTS]
    observed = set()
    for i, word in enumerate(w):
        charges = [(0, 1, weak)[a] for a in word]
        literal = "".join(".CW"[a] for a in word)
        assert new[i] == ex.price(literal, weak)
        assert ex.paired(literal, weak) == -sum(
            charges[j] * charges[k] * (k - j) for j, k in combinations(range(7), 2)
        )
        for source, amplitude in zip(ex.STARTS, v[i], strict=True):
            if abs(amplitude) > 1e-12:
                assert abs(amplitude) > 0.12
                observed.add((source, literal))
    assert observed == set(ex.pairs())
    selected = (w[:, ex.SITES] != 0).all(axis=1)
    effect = v[selected].conj().T @ v[selected]
    floor = record[side]["hit_per_tag_billion"] * 1e-9
    assert floor < np.linalg.eigvalsh(effect)[0] < floor + 1e-9
    # A sharp store keeps the terms from each group of equal G14 prices.
    sharp = effect * (old[:, None] == old)
    assert np.linalg.eigvalsh(sharp)[0] >= floor
    assert record[side]["hit_per_launch_million"] >= (1796 if side == "N" else 606)
