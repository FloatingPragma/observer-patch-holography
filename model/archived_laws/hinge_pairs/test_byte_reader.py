"""Audit one-byte comparisons, the odd-ring proof and damage at the promised radius."""

from itertools import combinations
import json
from pathlib import Path
import numpy as np
import pytest

from . import byte_reader as reader, byte_trial
from .middle import middle
from .test_late import small


@pytest.mark.parametrize("control", [False, True])
def test_one_byte(control):
    rows = byte_trial.survey(control)
    root = Path(__file__).parent
    if control:
        root = root.parent / "hinge_corners"
    if rows != json.loads((root / "byte.json").read_text()):
        pytest.fail("Changed comparison over the field")
    assert sum(r["lanes"] for r in rows) == 5100
    assert sum(r["held"] for r in rows) == 40800
    assert all(r["gain_square"] == (25 if control else 80) for r in rows)


def test_ties_and_damage():
    p = reader.P
    with pytest.raises(ValueError, match="Underdetermined"):
        reader.recover(np.zeros((2, 3, 22), dtype=np.uint8))
    # Three parallel contacts between two homes have no odd ring.
    a = np.array([1] * 3 + [-1] * 3)
    mate = np.array([3, 4, 5, 0, 1, 2])
    blank = np.zeros((1, 6), dtype=np.int64)
    with pytest.raises(ValueError, match="tie"):
        middle(mate, a, blank, blank)
    data = (small() % p).astype(np.uint8)
    rule = reader.recover(data)
    saved = np.concatenate(
        [v[:, 7 - o : 22 - o] for v, o in zip(data, rule.starts, strict=True)]
    ).T.astype(np.int64)
    guessed = middle(rule.mate, rule.a, saved[:-2], saved[2:])
    assert np.array_equal(guessed, saved[1:-1])
    bad = saved.copy()
    bad[0, 0] = (bad[0, 0] + 1) % p
    with pytest.raises(ValueError, match="Incompatible"):
        middle(rule.mate, rule.a, bad[:-2], bad[2:])
    for errors in combinations(range(15), 3):
        changed = saved.copy()
        changed[list(errors)] = (changed[list(errors)] + np.arange(1, 4)[:, None]) % p
        if not np.array_equal(rule.correct(changed), saved):
            pytest.fail(f"Missed correction at {errors}")


def test_every_candidate_small():
    data = (small() % reader.P).astype(np.uint8)
    x, f = reader.design(data.astype(np.int64))
    found = reader.matches(data)
    for i, features in enumerate(f):
        row = []
        for k, r in enumerate(x):
            if k // 3 == i // 3:
                continue
            for lag in reader.LAGS:
                value = reader.identify(features, r, lag)
                if value is not None:
                    row.append((k, lag, *value))
        if row != found[i]:
            pytest.fail(f"Filter changed the candidates at lane {i}")
