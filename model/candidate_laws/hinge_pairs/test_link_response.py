"""Audit calibration on actual packets with the slots hidden and a damaged reply."""

from fractions import Fraction as Q
import json
from pathlib import Path
import numpy as np
import pytest

from ..hinge import law
from ..hinge.screen import Screen
from .kernel import release
from . import link_pair, link_single, link_response, link_trial


@pytest.mark.parametrize("control", [False, True])
@pytest.mark.parametrize("mode", ["panel", "short", "single"])
def test_full_contacts(control, mode):
    root = Path(__file__).parent
    if control:
        root = root.parent / "hinge_corners"
    rows = link_trial.survey(control, mode)
    if rows != json.loads((root / f"link_{mode}.json").read_text()):
        pytest.fail("Changed opening, replay or predictions")
    for row in rows:
        n = 20 * 4 ** row["level"]
        assert sum(row["rates"].values()) == n
        assert row["gain"] == (5 if control else 315)
        assert row["held"] == n * (8 if mode == "single" else 9)
        if mode == "single":
            assert len(row["mixed"]) == 12 and set(row["mixed"]) <= {1, 3, 5}
            assert 0 < row["calibrators"] < n
        else:
            assert row["sides"] == 3 * n // 2
            assert row["wrong_slots"] > 0
            assert (row["constant_misses"] == 0) == control


def test_each_side_alone():
    s = Screen(0)
    op = law.opening(s, 14130270)
    book, _ = release(s, op, 2)
    gain, rates, _ = link_single.read(book, s.across, s.back)
    for i, k in zip(*s.sides(), strict=True):
        j, b = s.across[i, k], s.back[i, k]
        mask = link_pair.outside(s, i, j)
        other, _ = release(s, op * mask[:, None] * mask[s.across], 2)
        left = np.stack([book[:, i], other[:, i]])
        right = np.stack([book[:, j], other[:, j]])
        assert link_pair.pair(left, k, right, b) == (gain, rates[i], rates[j])
        with pytest.raises(ValueError, match="second direction"):
            link_pair.pair(left[[0, 0]], k, right[[0, 0]], b)
    left[:, 1, :, k] *= 2
    with pytest.raises(ValueError, match="Unequal gains"):
        link_pair.pair(left, k, right, b)


def test_slots_and_failures():
    s = Screen(0)
    book, _ = release(s, law.opening(s, 14130274), 2)
    g, rates, local = link_single.read(book, s.across, s.back)
    assert None in local
    # Slot names at the first and second exchange can differ at each home.
    shifted = book.copy()
    for i in range(len(rates)):
        shifted[0, i] = np.roll(book[0, i], i, axis=0)
        shifted[1, i] = np.roll(book[1, i], i + 1, axis=0)
    a, b, c = link_single.read(shifted, s.across, s.back)
    assert a == g and np.array_equal(b, rates) and c == local
    shifted[1, 0, 0, 0] += 1
    with pytest.raises(ValueError):
        link_single.read(shifted, s.across, s.back)
    with pytest.raises(ValueError, match="calibration|monotone"):
        link_response.solve((6, Q(0), 0), (6, Q(0), 0))
    with pytest.raises(ValueError, match="rational"):
        link_response.solve((6, Q(12), Q(2)), (6, Q(12), Q(2)))


def test_column_conditions():
    for level in range(4):
        s = Screen(level)
        signs = link_pair.columns(s)
        masks = link_trial.masks(s)
        assert len(signs) == 4 and len(masks) <= 64
        for i, row in enumerate(s.across):
            assert len(set(map(tuple, signs[:, row].T))) == 3
            block = {i}
            for _ in range(4):
                block.update(s.across[list(block)].ravel())
            block.remove(i)
            assert not (masks[:, i] @ masks[:, list(block)]).any()
