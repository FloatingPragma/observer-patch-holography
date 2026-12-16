"""Independent forward projection, clock and retained-sign checks."""

from fractions import Fraction
from itertools import product
import json

import numpy as np
import pytest

from . import exterior_pair as ep
from . import live_bit as h

n = h.n


def sequential(x, start):
    """Read all 32 branches directly on signed launch differences."""
    if start == "A":
        x = n.B @ x @ n.B.conj().T
    result = []
    for word in product(range(2), repeat=5):
        y = x
        for block in start + ("A" if start == "B" else "B"):
            for k in (0, 1) if block == "B" else (2, 3, 4):
                p = n.P[h.ORDER[k]]
                e = p if word[k] else n.ID - p
                y = e @ y @ e
            gate = n.A if block == "A" else n.B
            y = gate @ y @ gate.conj().T
        result.append(np.trace(y).real)
    return np.array(result)


def test_replay_and_reversals():
    data = h.report()
    assert data == json.loads(h.OUT.read_text())
    assert data["switching_rank"] == [17, 18]
    assert data["best_fair_B_by_retained"] == ["0", "0", "1/32", "1/8", "11/64"]
    fair = np.array(data["fair_B"]["tickets"]) / 2
    assert fair @ sequential(n.ID, "B") == 20 * 47 / 80
    for start in "BA":
        e = h.panel(start)
        r = h.columns(e)[1:]
        assert all(
            row == r[int("".join(f"{i:05b}"[j] for j in (1, 0, 4, 3, 2)), 2)]
            for i, row in enumerate(r)
        )
        for key in (start, "either"):
            record = data["randomized"][key]
            p = np.array(list(map(float, map(Fraction, record["yes"]))))
            gain = float(Fraction(record["gain"]))
            for d in ep.differences().values():
                w = sequential(d, start)
                np.testing.assert_array_equal(w, np.einsum("aij,ji->a", e, d))
                assert p @ w == pytest.approx(
                    gain * np.vdot(n.Q, d).real, abs=1e-10, rel=0
                )
        zero = sequential(ep.differences()["minus_V0"], start)
        assert fair @ zero == (0 if start == "B" else -25 / 8)


def test_short_rule_and_omission():
    seq = (1, 0, 2)
    for later in (0, 2, 4):
        assert h.best(h.panel("B", (1, 3, later)), 2)[0] == 0
    t = (0, 2, 1, 2, 1, 0, 2, 0)
    omit = h.panel("B", seq)
    keep = h.retain(h.panel(), seq)
    v = ep.differences()["minus_V0"]
    yes = sum(c * x for c, x in zip(t, keep, strict=True)) / 2
    assert yes.trace() == 20 * 7 / 16
    assert h.c.exact_rows([32 * yes - n.Q]).is_zero()
    assert np.vdot(sum(c * x for c, x in zip(t, omit, strict=True)), v) == -10
    # Direct exhaustive check on these two 8-word panels.
    for table, want in [(keep, Fraction(1, 32)), (omit, Fraction(0))]:
        q, *rows = h.coordinates(h.columns(table))
        sums = np.array(list(product(range(3), repeat=8))) @ np.array(rows)
        best = max(z for x, y, w, z in sums if x == y == w == 0)
        assert Fraction(int(best), 2 * q[-1]) == want == h.best(table, 2)[0]
