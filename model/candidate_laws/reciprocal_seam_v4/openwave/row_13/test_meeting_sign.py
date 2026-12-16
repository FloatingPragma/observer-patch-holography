"""An all-attempt witness at two fixed holders, without the three-window filter."""

import numpy as np
import pytest

from ...dynamics import Sector
from . import meeting_price as p


def test_local_score_and_untrusted_control():
    j = np.arange(3)
    w = np.exp(2j * np.pi / 3)
    bases = [np.eye(3)] + [
        w ** ((a * j[:, None] ** 2 + np.outer(j, j)) % 3) / np.sqrt(3) for a in j
    ]
    swap = np.eye(9).reshape(3, 3, 9).transpose(1, 0, 2).reshape(9, 9)
    total = np.zeros_like(swap, complex)
    rho = (np.eye(9) + swap) / 36 + (np.eye(9) - swap) / 9
    for a, x in enumerate(bases):
        for b, y in enumerate(bases):
            # Invariant pairs give independent flat answers at different settings.
            np.testing.assert_allclose(
                abs(x.conj().T @ y) ** 2,
                np.eye(3) if a == b else np.full((3, 3), 1 / 3),
                atol=1e-14,
                rtol=0,
            )
            basis = np.kron(x, y)
            table = np.diag(basis.conj().T @ rho @ basis).reshape(3, 3)
            lookup = (5 - 3 * np.eye(3)) / 36 if a == b else np.full((3, 3), 1 / 9)
            np.testing.assert_allclose(table, lookup, atol=1e-14, rtol=0)
        same = np.column_stack([np.kron(u, u) for u in x.T])
        total += same @ same.conj().T
    np.testing.assert_allclose(np.eye(9) - total, -swap, atol=1e-14, rtol=0)
    # A product 0,1 answering only in basis 0 fakes +1/4 if loss counts as vacancy.
    assert 4 / 16 > 0 and (4 - 3 * 12) / 16 < 0


@pytest.mark.parametrize(
    "side,meet,advantage", [("N", 0.02406, 0.00956), ("P", 0.02175, 0.00599)]
)
def test_unguarded_tips(side, meet, advantage):
    f = p.f
    t = f.staged.t
    _, slots = f.guide.three_returns.chart()
    words, v, _ = f.staged.free(side, slots)
    guide, _ = t.f.panel(side)
    data, _ = t.extension(guide, side)
    phase = np.exp(-1j * (data[-1] ** 2).sum(1) / 108)[:, None, None]
    turns = [((1 - 1j) * np.eye(5) + (1 + 1j) * s) / 2 for s in guide.signs]
    for length, k in ((3, 6), (1, 7)):
        v *= phase**length
        t.m.gate(k, data, turns)(v)
    hit = (words[:, 8] == 1) & (words[:, 9] == 1)
    rank = (words[hit, :8] == 1).sum(1)
    assert set(rank) == {2, 3, 4}
    e = data[-1][hit, 8]
    probability = {z: p.hop(1 - 2 * z) * p.hop(1 + 2 * z) ** 2 for z in np.unique(e)}
    x = v[hit] * np.sqrt([probability[z] for z in e])[:, None, None]
    even = (x + np.asarray(guide.signs)[rank] @ x) / 2
    total, even = [np.asarray(t.facts(t.gram(a))) / t.UNIT for a in (x, even)]
    for rates, limit, err in (
        (total, meet, 4e-8),
        (total - 2 * even, advantage, 12e-8),
    ):
        a, b, c, d = rates
        mid = (a + b) / 2
        assert mid - np.linalg.norm([a - mid, c - mid, d - mid]) - err > limit


def test_held_near_turn():
    _, slots = p.f.guide.three_returns.chart()
    assert tuple(slots[404:409]) == (1, 2, 3, 2, 1)
    assert tuple(slots[425:428]) == (2, 1, 2)
    # Equal charges leave every possible gap field unchanged on both orders.
    for e in (-3, -2, -1, 1, 2, 5):
        s = Sector([(407, 408)], {407: 1, 408: 2}, [e])
        after = np.column_stack([s.evolve(1, x) for x in np.eye(2)])
        u = np.eye(2)[s.swaps[0]]
        np.testing.assert_allclose(after.conj().T @ u @ after, u, atol=1e-14, rtol=0)
