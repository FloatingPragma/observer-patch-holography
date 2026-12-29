"""Erase the target products and use only other homes' readings."""

from collections import Counter

import pytest

from . import reader, recovery, trial


def test_all_launch_masks_by_linearity():
    near = trial.neighbours(1)
    for h in range(80):
        initial = 1 << h
        delta = (initial,) + reader.free(near, 0, initial, 10)
        assert recovery.compare(near, delta) == 0


def test_two_peers_never_suffice():
    near = trial.neighbours(1)
    assert Counter(recovery.ambiguity(near)) == {7: 120, 9: 120}
    with pytest.raises(ValueError):
        recovery.recover(((0,) * 9,) * 2)
    with pytest.raises(ValueError):
        recovery.recover(((0,) * 11,) * 3)


@pytest.mark.parametrize("level", [0, 1])
def test_three_reconstructions(level):
    near = trial.neighbours(level)
    for u in (0, 1, 0x3175):
        for d in (0, 1, 0x95313):
            delta = (d,) + reader.free(near, u, d, 4 if level == 0 else 10)
            assert recovery.measures(near, u, delta) == len(near) * len(delta)


def test_openings_at_one_contact():
    # Exhaust both contact modes and both other modes without the chart.
    from itertools import product

    for fast, left, right, hidden, x, a, b, v, w in product((0, 1), repeat=9):
        first = x ^ (fast & (x ^ hidden)) ^ (left & (x ^ a)) ^ (right & (x ^ b))
        next_value = (
            x
            ^ ((1 - fast) & (x ^ hidden))
            ^ (left & (first ^ v))
            ^ (right & (first ^ w))
        )
        next_value ^= ((1 - left) & (x ^ a)) ^ ((1 - right) & (x ^ b))
        other = (
            (left, v if left and not fast else a),
            (right, w if right and not fast else b),
        )
        assert recovery.launch(fast, (x, first, next_value), other) == hidden


def test_lower_bound_with_indistinguishable_launches():
    """Find actual launch changes invisible to any proposed single extra bit."""
    near = trial.neighbours(1)
    u = trial.signals(trial.law.settle(1, 14601000))[0]
    # Keep launch labels while eliminating the neighbours' full responses.
    traces = [(1 << j,) + reader.free(near, u, 1 << j, 10) for j in range(80)]
    counts = Counter()
    for i, adj in enumerate(near):
        mask = sum(1 << a for a in adj)
        basis = {}
        kernel = []
        for trace in traces:
            visible = sum((row & mask) << (80 * t) for t, row in enumerate(trace))
            while visible:
                k = visible.bit_length() - 1
                if k not in basis:
                    basis[k] = (visible, trace)
                    break
                x, y = basis[k]
                visible ^= x
                trace = tuple(a ^ b for a, b in zip(trace, y, strict=True))
            if not visible:
                assert all(not row & mask for row in trace)
                kernel.append(trace)
        target = tuple(t[0] >> i & 1 for t in kernel)
        if not any(target):
            counts[0] += 1
            continue
        extra = {
            tuple(t[p] >> h & 1 for t in kernel)
            for a in adj
            for h in near[a]
            if h != i
            for p in range(11)
        }
        # Distinct nonzero binary functionals admit a change that sets the
        # target while keeping that one reading clear. A zero reading does too.
        counts[1 if target in extra else 2] += 1
    assert counts[2] > 0
    assert [counts[i] for i in range(3)] == recovery.witness_counts(near, u)
