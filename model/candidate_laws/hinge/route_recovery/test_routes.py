"""Adversarial controls and replay of the exact Hinge records."""

from fractions import Fraction
from pathlib import Path
from hashlib import sha256
import json

import numpy as np
import pytest

from .weights import infer_fractions
from .. import law
from ..run import targets
from ..screen import Screen
from . import blocks, means, pairs, replay, reports, routes, transfer


@pytest.mark.parametrize(
    "module,record",
    [
        (replay, "receipts"),
        (pairs, "pairs"),
        (blocks, "blocks"),
        (reports, "reports"),
        (means, "means"),
    ],
)
def test_replay(module, record):
    assert module.collect() == json.loads(
        Path(__file__).with_name(record + ".json").read_text()
    )


def test_erased_triangle_has_two_settled_lifts():
    old, fine = Screen(1), Screen(2)
    target = targets(old, "flat")
    table, _, _ = law.settle_one_by_one(old, law.opening(old, 917), target)
    changed = table.copy()
    for k in range(3):
        changed = replay.flip(old, changed, 0, k)
    stem = law.opening(old, 342)
    missing = changed != table
    assert missing.sum() == 6
    receipts = []
    for z in (table, changed):
        assert np.array_equal(law.votes(old, z), target)
        signs = routes.expand(fine, z, stem)
        rows = replay.release(fine, signs, targets(fine, "flat"), 0, 2)
        assert np.all(rows[0] == 3)
        a, b, u = routes.routes(fine, rows[1])
        assert np.array_equal(stem, u)
        assert np.array_equal(a, b) and np.array_equal(a, z)
        receipts.append(rows[1])
        masked = np.where(missing, 0, a)
        with pytest.raises(ValueError, match="cycle"):
            routes.recover(old, masked, target)
    assert np.count_nonzero(receipts[0] != receipts[1]) == 12
    with pytest.raises(ValueError, match="Erase both"):
        bad = table.copy()
        bad[0, 1] = 0
        routes.recover(old, bad, target)
    with pytest.raises(ValueError, match="corner vote"):
        routes.recover(old, replay.flip(old, table, 0, 1), target)


@pytest.mark.parametrize("rule", ["hinge", "flat"])
def test_frame_changes_cancel_at_internal_homes(rule):
    screen = Screen(2)
    target = targets(screen, rule)
    start = law.opening(screen, 8391)
    original = replay.release(screen, start, target, 3, 1)
    for h in (0, 1, 2, 3):
        changed = replay.release(
            screen, pairs.change_frame(screen, start, [h]), target, 3, 1
        )
        assert np.array_equal(changed[0], original[0])
        for before, after in zip(
            routes.routes(screen, original[1])[:2],
            routes.routes(screen, changed[1])[:2],
            strict=True,
        ):
            expected = pairs.change_frame(Screen(1), before, [0]) if h == 3 else before
            assert np.array_equal(after, expected)


def test_same_mean_history_forever():
    s = Screen(0)
    target = targets(s, "hinge")
    base, _, _ = law.settle_one_by_one(s, law.opening(s, 321), target)
    a = pairs.change_frame(s, base, [2, 4, 9, 10, 15, 17, 18, 19])
    b = pairs.change_frame(s, a, [7, 9, 11, 13, 14, 15, 16, 17, 18, 19])
    assert np.count_nonzero(a != b) == 20
    ones = np.ones(s.n_homes, dtype=int)
    v = means.means(s, a, ones)
    for signs in (a, b):
        assert np.array_equal(means.means(s, signs, ones), v)
        assert np.array_equal(means.means(s, signs, v), -ones)
    left, right = [replay.release(s, z, target, 0, 8) for z in (a, b)]
    assert np.all(left[0] == 3) and np.all(right[0] == 3)
    assert not np.array_equal(left[1], right[1])
    for x, y in zip(left, right, strict=True):
        assert np.array_equal(x.sum(axis=1), y.sum(axis=1))
    with pytest.raises(ValueError, match="Unresolved"):
        routes.from_means(s, left[0][:, 0], left[1].sum(axis=1) // 3, target)


@pytest.mark.parametrize(
    "rule,initial,delta,distinct",
    [
        ("hinge", 0xD00064C00102E409030, 0xC03F90600A0F9F0A0FA, 18),
        ("flat", 0x400255180000C16306C0, 0x6F00A5C300005093095F, 14),
    ],
)
def test_one_first_mean_is_insufficient(rule, initial, delta, distinct):
    s = Screen(1)
    target = targets(s, rule)
    base, _, _ = law.settle_one_by_one(s, law.opening(s, 321), target)

    def frame(start, mask):
        return pairs.change_frame(
            s, start, [h for h in range(s.n_homes) if mask >> h & 1]
        )

    a = frame(base, initial)
    b = frame(a, delta)
    assert np.count_nonzero(a != b) == 72
    x, y = [replay.release(s, z, target, 0, 2) for z in (a, b)]
    assert np.all(x[0] == 3) and np.all(y[0] == 3)
    assert np.array_equal(x[1].sum(axis=1), y[1].sum(axis=1))
    assert np.count_nonzero(x[2].sum(axis=1) != y[2].sum(axis=1)) == distinct
    for z in (a, b):
        other = pairs.change_frame(s, z, np.arange(3, s.n_homes, 4))
        first, second = [
            replay.release(s, q, target, 0, 1)[1].sum(axis=1) // 3 for q in (z, other)
        ]
        name, got = means.identify(s, first, second)
        assert name == rule and np.array_equal(got, z)
        with pytest.raises(ValueError, match="spoke"):
            means.identify(s, first, first)


def test_different_rules_share_one_first_mean_on_level_one():
    s = Screen(1)
    base, _, _ = law.settle_one_by_one(s, law.opening(s, 321), targets(s, "hinge"))
    a = pairs.change_frame(
        s, base, [h for h in range(s.n_homes) if 0x190005000D19C244A030 >> h & 1]
    )
    p = np.array(
        [1 - 2 * ((0x2BE718097FE >> i) & 1) for i in range(s.n_corners)], dtype=np.int8
    )
    b = a * p[s.homes] * np.roll(p[s.homes], -1, axis=1)
    x, y = [
        replay.release(s, z, targets(s, rule), 0, 2)
        for z, rule in ((a, "hinge"), (b, "flat"))
    ]
    assert np.count_nonzero(a != b) == 120
    assert np.all(x[0] == 3) and np.all(y[0] == 3)
    assert np.array_equal(x[1].sum(axis=1), y[1].sum(axis=1))
    assert np.count_nonzero(x[2].sum(axis=1) != y[2].sum(axis=1)) == 26


def test_spoiled_branch_and_successful_repeat_control():
    ks = np.stack(
        [2 * transfer.IDENTITY + w * transfer.EXCHANGE for w in transfer.SIGNS]
    )
    for a in ks:
        for b in ks:
            assert transfer.repeated(-7 * a @ b, ks)
        assert not transfer.repeated(a, ks)
    assert not transfer.repeated(np.zeros_like(ks[0]), ks)
    ks[0, 0, 3] *= -1
    with pytest.raises(AssertionError):
        transfer.check_transfer(ks)


def test_shortcuts_and_later_return():
    for rule in ("hinge", "flat"):
        for level in (1, 2, 3):
            s = Screen(level)
            target = targets(s, rule)
            for apart in (False, True):
                selected = blocks.layout(s, None, apart)
                rows = np.array(
                    list(blocks.bookings(s, selected, target, 611003, None, sha256()))
                )
                out, _ = blocks.read_lanes(s, selected, rows, 2)
                avg = rows.sum(axis=-1) // 3
                wrong = np.count_nonzero(out != blocks.read_means(s, selected, avg, 2))
                assert wrong == (16 if level < 3 and not apart else 0)
                if apart and level >= 2:
                    later, _ = blocks.read_lanes(s, selected, rows, 4)
                    after = blocks.read_means(s, selected, avg, 4)
                    for i, w in enumerate(transfer.SIGNS):
                        expected = 8 * transfer.IDENTITY - 5 * w * transfer.EXCHANGE
                        assert np.array_equal(later[blocks.SINGLES, i], expected)
                        scale = 20 if rule == "hinge" else 4
                        expected = (
                            scale * transfer.IDENTITY - 21 * w * transfer.EXCHANGE
                        )
                        assert np.array_equal(after[blocks.SINGLES, i], expected)


def test_balance_requires_the_measured_replies():
    s = Screen(1)
    selected = blocks.layout(s, None, True)
    target = targets(s, "hinge")
    rows = np.array(list(blocks.bookings(s, selected, target, 611003, None, sha256())))
    blocks.check_gain(s, rows)
    out, _ = blocks.read_lanes(s, selected, rows, 2)
    assert out[7].tolist() == [[2, 3, 3, 1], [2, 1, 1, -1]]
    blocks.check_balance(blocks.INPUTS, out, blocks.LABELS)
    rates = infer_fractions(blocks.INPUTS, out, blocks.LABELS)
    assert (rates[1], rates[6], rates[7]) == (
        Fraction(1, 2),
        Fraction(9, 10),
        Fraction(23, 30),
    )
    # Reversing the isolated double preserves its hidden share but changes
    # its local replies relative to those in the three-input preparation.
    changed = out.copy()
    changed[6] = out[6, ::-1]
    with pytest.raises(AssertionError):
        infer_fractions(blocks.INPUTS, changed, blocks.LABELS)
    out[7] = out[7, ::-1]
    with pytest.raises(AssertionError):
        blocks.check_balance(blocks.INPUTS, out, blocks.LABELS)

    # Spoil one actual reply from home 1 after the first single input.
    assert sorted(abs(rows[1, 1, 1] - rows[0, 1, 1])) == [0, 0, 3]
    rows[1, 2, s.across[1, 0], s.back[1, 0]] += 1
    with pytest.raises(AssertionError):
        blocks.check_gain(s, rows)
