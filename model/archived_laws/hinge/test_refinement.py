"""Run the official repair independently on both screens, then compare records."""

import numpy as np
import pytest

from . import law
from .refinement import ParentReading, matched_opening, parent_launch, parent_reading
from .run import targets
from .screen import Screen


def _run(screen, opening, rule="hinge", root=0, rank=None):
    # Use the same paired sign placement and exact packet steps at both levels.
    h, k = screen.sides()
    initial = law.place(screen, h, k, opening[h, k])
    assert np.array_equal(initial, opening)
    signs, flips, deposits = law.settle(screen, initial, targets(screen, rule), root, rank)
    first = law.step(screen, signs, law.start(screen, deposits))
    second = law.step(screen, signs, first)
    return flips, first, second


def _direct(screen, run):
    """Read the coarse journals and the first three received integers."""
    (h, k), first, _ = run
    x = np.zeros_like(first)
    x[h, k] = x[screen.across[h, k], screen.back[h, k]] = 1
    settled = np.sign(first[screen.across, screen.back])
    opening = settled * (1 - 2 * x)
    return [
        ParentReading(tuple(a), tuple(b), tuple(c), int(w.sum() // 3))
        for a, b, c, w in zip(opening, x, settled, first)
    ]


def _read(run):
    _, first, second = run
    out = []
    for a, b in zip(first[3::4], second[3::4]):
        try:
            out.append(parent_reading(a, b))
        except ValueError:
            out.append(None)
    return out


def _compare_layers(old, fine, root, old_seq, fine_seq):
    parent, layers = law.tree(old, root)
    up, refined = law.tree(fine, root)
    active = np.zeros(old.n_corners, dtype=bool)
    active[old.homes[old_seq]] = True
    expected = []
    for d in reversed(range(1, len(layers))):
        layer = layers[d]
        later = refined[2 * d]
        assert np.array_equal(layer, later[later < old.n_corners])
        assert np.array_equal(up[up[layer]], parent[layer])
        children = layer[active[layer]]
        expected.extend(children)
        expected.extend(up[children])
    h, k = fine_seq
    assert np.array_equal(fine.homes[h, k], expected)
    assert np.array_equal(fine.homes[h, (k + 1) % 3], up[expected])


def _match(old, fine, initial, root=0, rule="hinge", other=False):
    lifted = matched_opening(old, fine, initial, rule)
    if other:
        # Reverse all interior arrows without disturbing any vote.
        lifted[3::4] *= -1
        for i in range(3):
            lifted[i::4, 1] *= -1
    fine_run = _run(fine, lifted, rule, root)
    predicted = _read(fine_run)
    old_run = _run(old, initial, rule, root)
    assert predicted == _direct(old, old_run)
    _compare_layers(old, fine, root, old_run[0], fine_run[0])
    # Both exterior halves keep the parent's settled orientation.
    sent = np.sign(fine_run[1][fine.across, fine.back])
    for i in range(3):
        assert np.array_equal(sent[i::4, 0], sent[((i + 1) % 3)::4, 2])
        assert np.array_equal(sent[i::4, 0], [r.settled[i] for r in predicted])
    return old_run, fine_run


@pytest.mark.parametrize("rule", ["hinge", "flat"])
@pytest.mark.parametrize("seed", [321, 881])
@pytest.mark.parametrize("level", range(5))
def test_two_triplets(level, seed, rule):
    old, fine = Screen(level), Screen(level + 1)
    initial = law.opening(old, seed)
    _, a = _match(old, fine, initial, rule=rule)
    _, b = _match(old, fine, initial, rule=rule, other=True)
    assert np.array_equal(a[1][3::4], -b[1][3::4])


def _reverse(screen, opening, h, k):
    a = opening.copy()
    a[h, k] *= -1
    a[screen.across[h, k], screen.back[h, k]] *= -1
    return a


def test_opening_examples_and_indistinguishable_lanes():
    old, fine = Screen(0), Screen(1)
    initial = law.opening(old, 321)
    _, (_, first, second) = _match(old, fine, initial)
    assert tuple(first[3]) == (12, 12, 15)
    assert tuple(second[3]) == (9, 3, -45)
    assert parent_reading(first[3], second[3]) == ParentReading(
        (-1, -1, -1), (1, 0, 1), (1, -1, 1), -5
    )
    _match(old, fine, law.opening(old, 881), root=7)
    seen = []
    for h, k in zip(*old.sides()):
        changed = _reverse(old, initial, h, k)
        coarse, lifted = _match(old, fine, changed)
        if (h, k) in ((0, 1), (1, 0)):
            assert tuple(lifted[1][19]) == (-9, 12, 12)
            assert tuple(lifted[2][19]) == (45, -33, -39)
            assert parent_reading(lifted[1][19], lifted[2][19]).first_mean == -11
            seen.append(tuple(coarse[1][4]))
    assert seen == [(-9, -9, -15), (-12, -9, -12)]


def test_null_and_mismatched_conventions():
    old, fine = Screen(0), Screen(1)
    initial = law.opening(old, 321)
    blank = law.settle(old, initial)[0]
    for run in _match(old, fine, blank):
        assert len(run[0][0]) == 0
    lifted = matched_opening(old, fine, initial)
    expected = _direct(old, _run(old, initial))
    # Only change the target, the root or the neighbour tie order.
    for kwargs in (dict(rule="flat"), dict(root=1), dict(rank=-np.arange(fine.n_corners))):
        assert _read(_run(fine, lifted, **kwargs)) != expected
    with pytest.raises(ValueError):
        matched_opening(old, old, initial)
    with pytest.raises(ValueError):
        parent_reading([0, 0, 0], [9, 9, 9])


def test_unmatched_openings():
    # Each row counts exact matches, rejections and wrong accepted predictions.
    totals = np.zeros((2, 3), dtype=int)
    for level in range(5):
        old, fine = Screen(level), Screen(level + 1)
        for seed in (321, 881):
            initial = law.opening(old, seed)
            expected = _direct(old, _run(old, initial))
            lifted = matched_opening(old, fine, initial)
            broken = _reverse(fine, lifted, 3, 0)
            independent = law.opening(fine, seed)
            for counts, opening in zip(totals, (broken, independent)):
                for answer, direct in zip(_read(_run(fine, opening)), expected):
                    counts[0 if answer == direct else 1 if answer is None else 2] += 1
    assert totals.tolist() == [[13610, 10, 20], [23, 12213, 1404]]


@pytest.mark.parametrize("level", range(5))
def test_pooled_prediction(level):
    old, fine = Screen(level), Screen(level + 1)
    for seed in (321, 881):
        initial = law.opening(old, seed)
        readings = _read(_run(fine, matched_opening(old, fine, initial)))
        signs, predicted = parent_launch(old, readings)
        # The direct coarse run is independent of the fine readings.
        settled, _, counts = law.settle(old, initial)
        direct = law.start(old, counts)
        for _ in range(8):
            predicted = law.step(old, signs, predicted)
            direct = law.step(old, settled, direct)
            assert np.array_equal(predicted, direct)

        # Even a self-consistent local reconstruction has to agree at the seam.
        r = readings[0]
        readings[0] = r._replace(settled=tuple(-s for s in r.settled))
        with pytest.raises(ValueError, match="orientations"):
            parent_launch(old, readings)
