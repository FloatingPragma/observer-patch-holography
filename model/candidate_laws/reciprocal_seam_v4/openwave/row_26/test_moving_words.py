"""Independent checks of the retained branch and coherence control."""

import json
from math import log
from pathlib import Path

import numpy as np
import pytest

from . import moving_words as w

n = w.n


def test_complete_reports():
    e = w.effects()
    np.testing.assert_array_equal(e @ e, e)
    np.testing.assert_array_equal(sum(e), n.ID)
    r = w.report()
    saved = json.loads(Path(w.__file__).with_suffix(".json").read_text())
    key = "support_log_gain_nats"
    saved[key] = pytest.approx(saved[key], abs=1e-13, rel=0)
    assert r == saved
    for key in ("moving", "uniform"):
        table = np.array(r[key])
        assert (table >= 0).all()
        np.testing.assert_array_equal(table.sum(axis=1), [160, 64, 64, 32])
        sizes = (table > 0).sum(axis=1)
        assert sizes.tolist() == [5, 5, 5, 1 if key == "moving" else 5]
    assert r["moving"][-1] == [0, 0, 0, 0, 32]
    assert r["uniform"][-1] == [1, 1, 2, 2, 26]
    assert r["support_log_gain_nats"] == pytest.approx(0.1 * log(5))


def test_inside_sign_and_dephasing():
    branch = w.old(1, 1)
    for sign in (1, -1):
        # Two exterior singlets, central 04 +/- 40.
        row = np.array(
            [
                (-1) ** ((a + e) // 4) * (sign if c else 1)
                if a != b and c != d and e != f
                else 0
                for a, b, c, d, e, f in n.WORDS
            ]
        )
        x = np.outer(row, row)
        np.testing.assert_array_equal(branch @ x, x)
        rates = np.einsum("aij,ji->a", w.effects(), n.B @ x @ n.B.conj().T)
        np.testing.assert_array_equal(
            rates, [0, 0, 0, 0, 8] if sign == 1 else [0.5, 0.5, 1, 1, 5]
        )
    moving = w.m.table(1, 1, -1)
    y = branch @ n.B @ moving @ n.B.conj().T @ branch
    assert not np.any(n.P[2] @ y)
    # Forgetting a sharp middle letter after selecting the old pair dephases 04 +/- 40.
    c = np.array(n.WORDS)[:, 2]
    np.testing.assert_array_equal(y * (c[:, None] == c), branch)
    np.testing.assert_array_equal(np.diag(np.diag(moving)), n.ID)
