"""Checks for the local Hinge services. The vectorized law supplies the answer key."""

from random import Random

import numpy as np
import pytest

from . import law
from .local_protocol import LocalProtocol
from .run import targets
from .screen import Screen


def arrivals(p):
    return np.array([[lane.arrivals for lane in row] for row in p.inbox])


def shuffled_run(p, seed):
    """Vary interleavings, including attempts before a service is ready."""
    s = p.screen
    tasks = [("commit", c) for c in range(s.n_corners)]
    tasks += [("send", h) for h in range(s.n_homes)]
    tasks += [("deliver", h, k) for h, k in np.ndindex(s.n_homes, 3)]
    rng = Random(seed)
    trace = []
    while True:
        rng.shuffle(tasks)
        start = len(trace)
        for name, *args in tasks:
            if getattr(p, name)(*args):
                trace.append((name, *args))
        if len(trace) == start:
            break
    assert len(trace) == s.n_corners + 4 * s.n_homes * p.horizon
    return trace


def dependencies(p, trace):
    """Match every delivery to its send and check the event order independently."""
    s = p.screen
    sent = [0] * s.n_homes
    delivered = np.zeros((s.n_homes, 3), dtype=int)
    done = set()
    for tag, i, *rest in trace:
        if tag == "commit":
            assert i not in done and done.issuperset(p.children[i])
            done.add(i)
            continue
        assert done.issuperset(s.homes[i])
        if tag == "send":
            assert min(delivered[i]) >= sent[i]
            sent[i] += 1
            for j in s.across[i]:
                assert sent[i] - max(0, sent[j] - 1) <= 2
        else:
            (k,) = rest
            delivered[i, k] += 1
            assert delivered[i, k] <= sent[s.across[i, k]]
    assert len(done) == s.n_corners
    assert sent == [p.horizon] * s.n_homes
    assert np.all(delivered == p.horizon)


def compare(p, opening, root=0, rank=None):
    s = p.screen
    final, (h, k), q = law.settle(s, opening, p.target, root=root, rank=rank)
    assert np.array_equal(p.signs, final)
    assert np.array_equal(law.votes(s, p.signs), p.target)
    assert np.array_equal(p.deposits, q)
    assert np.all(p.decisions != 0)
    assert np.array_equal(np.flatnonzero(p.decisions != p.target), np.sort(s.homes[h, k]))
    assert p.sent == [p.horizon] * s.n_homes
    words = law.start(s, q)
    books = arrivals(p)
    assert books.shape == (s.n_homes, 3, p.horizon)
    for t in range(p.horizon):
        words = law.step(s, final, words, exact=True)
        assert np.array_equal(books[:, :, t], words)
    for row in p.inbox:
        for lane in row:
            assert lane.available == len(lane.queue) == min(p.horizon, 1)
            assert lane.queue == lane.arrivals[-1:]


@pytest.mark.parametrize("level", range(4))
@pytest.mark.parametrize("rule", ["hinge", "flat", "mixed"])
def test_same_commits_under_different_service_orders(level, rule):
    s = Screen(level)
    opening = law.opening(s, 321 if rule == "hinge" else 881)
    root, rank = 0, None
    if rule == "mixed":
        rng = np.random.default_rng(219 + level)
        target = rng.choice([-1, 1], s.n_corners)
        target[-1] = (-1) ** s.n_sides * target[:-1].prod()
        root = s.n_corners - 1
        rank = rng.permutation(s.n_corners)
    else:
        target = targets(s, rule)

    a = LocalProtocol(s, opening, 8, target, root, rank)
    b = LocalProtocol(s, opening, 8, target, root, rank)
    first, second = shuffled_run(a, 11), shuffled_run(b, 37)
    assert first != second
    dependencies(a, first)
    dependencies(b, second)
    compare(a, opening, root, rank)
    compare(b, opening, root, rank)
    assert np.array_equal(a.decisions, b.decisions)
    assert np.array_equal(arrivals(a), arrivals(b))


def test_local_release_and_two_occupied_slots():
    s = Screen(1)
    opening = law.opening(s, 321)
    p = LocalProtocol(s, opening, 8)
    # Starving the leaves can stall an attempt-only scheduler indefinitely.
    for _ in range(20):
        assert not p.commit(0)
    assert not p.decisions.any()
    while any([p.commit(c) for c in range(1, s.n_corners)]):
        pass
    assert not p.decisions[0] and not p.send(0)
    h = next(i for i in range(s.n_homes) if p.released(i) and all(p.released(j) for j in s.across[i]))
    assert p.send(h)
    for k, j in enumerate(s.across[h]):
        assert p.send(j)
        assert p.deliver(h, k)
    assert p.send(h)
    assert not p.send(h)
    j, b = s.across[h, 0], s.back[h, 0]
    lane = p.inbox[j][b]
    expected = list(lane.queue)
    assert len(expected) == 2 and lane.available == 0
    assert p.deliver(j, b) and p.deliver(j, b)
    assert not p.deliver(j, b)
    assert lane.arrivals == expected
    assert not p.decisions[0]
    compare(p.run(), opening)


def test_tree_changes_a_received_word():
    s = Screen(0)
    opening = law.opening(s, 321)
    for root, rank, word in ((0, None, -147), (1, None, 45), (0, np.arange(s.n_corners)[::-1], -429)):
        p = LocalProtocol(s, opening, 4, root=root, rank=rank).run()
        compare(p, opening, root, rank)
        assert p.inbox[0][0].arrivals[3] == word


def test_causal_support_on_identical_settled_signs():
    s = Screen(2)
    base = LocalProtocol(s, law.opening(s, 321), 0).run().signs
    changed = base.copy()
    j, b = s.across[0, 0], s.back[0, 0]
    changed[0, 0] *= -1
    changed[j, b] *= -1
    a, z = (LocalProtocol(s, signs, 8) for signs in (base, changed))
    assert shuffled_run(a, 17) == shuffled_run(z, 17)
    assert np.array_equal(a.signs, z.signs)
    differences = np.any(arrivals(a) != arrivals(z), axis=1)
    reachable = a.deposits != z.deposits
    assert set(np.flatnonzero(reachable)) == {0, j}
    for t in range(8):
        reachable |= reachable[s.across].any(axis=1)
        assert differences[:, t].any()
        assert np.all(reachable[differences[:, t]])
    assert differences[:, 0].sum() > 2


def test_confirmation_without_reversal_and_impossible_target():
    s = Screen(0)
    opening = law.opening(s, 321)
    base = LocalProtocol(s, opening, 0).run().signs
    p = LocalProtocol(s, base, 0)
    assert not p.decisions.any()
    compare(p.run(), base)
    assert np.all(p.deposits == 3)
    impossible = np.ones(s.n_corners)
    impossible[0] *= -1
    with pytest.raises(ValueError, match="Infeasible"):
        LocalProtocol(s, opening, 0, target=impossible)
