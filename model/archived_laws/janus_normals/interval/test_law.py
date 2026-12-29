"""Check the terminal reports against exact unread turns and matched private tapes."""

from itertools import product
from multiprocessing.pool import ThreadPool
import os
from random import Random

import pytest

from . import law as held
from .. import law
from ..rotor import measure, word


def test_terminal_directions():
    # Sum the verdicts over both tie signs for each normal. In units of
    # 1/(5+5 phi), the small and large normal weights are 1 and phi.
    for u, r in product(law.PORTS, repeat=2):
        target = word.history(r, ())
        for k in range(10):
            for q in law.PORTS:
                weights = []
                for group in (law.SMALL[q], law.LARGE[q]):
                    total = 0
                    for i, bits in product(group, (0, 2)):
                        x, y, ticket = held.answer(u, r, k, True, q, (i, bits))
                        sense = int(law.SIGN[q][i] > 0)
                        assert y == 1 and ticket == (i, bits + sense)
                        closed = held.answer(u, r, k, False, q, (i, bits + 1))
                        assert closed == (-x, -1, (i, bits + 1 - sense))
                        total += x
                    weights.append(total)
                assert word.Number(*weights) == word.TWO * target[q]
            target = word.advance(target, u)
        assert target == word.history(r, ())


def test_matched_tapes():
    changed = thinned = False
    for u, seed in product(law.PORTS, range(8)):
        results = {}
        states = set()
        for split, thin in product((False, True), repeat=2):
            rng = Random(seed)
            results[split, thin] = held.poll(rng, u, split, thin)
            states.add(rng.getstate())
        assert len(states) == len({row[2:] for row in results.values()}) == 1
        changed |= results[True, False][0] != results[False, False][0]
        for split in (False, True):
            k, clear, *_ = results[split, False]
            j, sparse, *_ = results[split, True]
            assert k == j and clear <= sparse
            thinned |= clear != sparse
    assert changed and thinned


def test_last_poll_and_cap(monkeypatch):
    # A latch and a turn survive a capped first stage. Only the last poll
    # of the second stage stops. The thinning draw is consumed even there.
    quiet = [(False, False)] * 2
    tape = iter([(False, True), (True, False), (False, False), (True, True)]
                + quiet * (2 * held.CAP - 3) + [(True, False)] * 2)
    monkeypatch.setattr(held, "compare", lambda *_: next(tape))
    rng, control = Random(23), Random(23)
    assert held.poll(rng, 0, True, False) == (1, False, 1, 2 * held.CAP)
    for _ in range(2 * held.CAP):
        control.getrandbits(2)
    assert rng.getstate() == control.getstate()


@pytest.mark.skipif(not os.environ.get("OPH_REPLAY_KERNEL"), reason="Pinned Collider required")
def test_collider():
    root = os.environ["OPH_REPLAY_KERNEL"]
    with ThreadPool(1) as pool:
        for level in (0, 1):
            runs = measure.verified(root, pool, level, 3 * level, 3, held.install, held.replay)
            assert sum(1 for _ in runs) == 3
