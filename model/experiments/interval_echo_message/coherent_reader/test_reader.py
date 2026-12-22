import numpy as np
import pytest
from .independent import trajectories
from .reader import blocks, scores


def record(v, f=()):
    live = np.zeros(240, complex)
    live[:len(v)] = v
    return blocks(live, f)


def test_identical_orthogonal_and_expired():
    a, b = record([1]), record([0,1])
    dead = record([], [1])
    for left, right, expected in ((a,a,.5), (dead,dead,.5), (a,b,1.)):
        panel, _ = scores(left, right)
        assert panel["quantum"] == expected


def test_phase_dephasing_and_sham():
    plus = np.sqrt(.05) * np.array([1.,1.])
    minus = plus * [1,-1]
    left, right = record(plus,[.9]), record(minus,[.9])
    panel, _ = scores(left, right)
    assert panel["classical"] == pytest.approx(.5)
    assert panel["quantum"] == pytest.approx(.55)
    same, _ = scores(left, record(plus,[.9]))
    assert same["quantum"] == pytest.approx(.5)
    rotated, _ = scores(left, record(minus*np.exp(.73j),[.9]))
    assert rotated == pytest.approx(panel)
    dephased = [(np.diag(np.diag(r)), w) for r,w in (left,right)]
    assert scores(*dephased)[0]["quantum"] == pytest.approx(panel["classical"])


def test_missing_timeout_and_renormalized_survival():
    for v, f in (([np.sqrt(.1)], []), ([1], [.9])):
        with pytest.raises(AssertionError):
            record(v,f)


def test_hand_mutation_changes_live_matrix():
    def first(hand):
        (_, (v, f)), = trajectories(1., (82,), hand, 1)
        return blocks(v, f)
    original, _ = first(2)
    moved, _ = first(3)
    assert np.max(abs(moved - original)) > 1e-6
