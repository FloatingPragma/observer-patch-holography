"""Check the opening mask, strict delay, force control and assignment tails."""
from itertools import product
import json

import numpy as np
import pytest
from scipy.special import ndtri

from . import field_tag as tag


def test_same_candidate_panel_from_any_hidden_word():
    slots = np.array([3, 0, 2])
    z = np.array([.2, -.7, .4, 1.])
    signs = np.array([1, -1, 1])
    bins = np.array([23333333, 109125, 389532901])
    for i, bits in enumerate(product((0, 1), repeat=3)):
        remainder = tag.BIN*(bins+.25+i/16)
        u = remainder+.5*np.array(bits)
        z[slots] = signs*ndtri((1+u)/2)
        panel, truth = tag.mask(z, slots)
        assert truth == i and np.all(panel[:, 1] == z[1])
        if not i:
            reference = panel.copy()
        np.testing.assert_array_equal(panel, reference)
        assert not np.shares_memory(panel, z)
        assert np.all(np.sign(panel[:, slots]) == signs)


def test_exact_tail_with_ties():
    table = np.tile(np.arange(8, dtype=float), (4, 1))
    truth = [1, 7, 3, 4]
    stats = tag.randomization(table, truth)
    assert stats["tail_count"] == sum(sum(x) >= sum(truth) for x in product(range(8), repeat=4))
    assert stats["correct"] == 1
    stats = tag.randomization(np.zeros((4, 8)), truth)
    assert stats["p"] == 1 and stats["map_words"] == [None]*4


def test_impossible_early_dependence():
    raw = np.zeros((3, 2, 4))
    mu = np.zeros((8, *raw.shape))
    mu[3, 2, 1] = 1.
    shell = tag.scores(raw, mu, np.array([0, 2]))
    assert shell[2]["first_difference"] == 2
    mu[4, 1, 1] = 1.
    with pytest.raises(ValueError, match="early"):
        tag.scores(raw, mu, np.array([0, 2]))


def test_replay_one_and_check_saved_assignments():
    book = json.loads((tag.HERE/"field_tag.json").read_bytes())
    key = "L1-7092"
    trial = tag.trial(key)
    assert trial["native_max"] < 1e-10
    assert trial["truth"] == book["trials"][key]["truth"]
    for old, new in zip(book["trials"][key]["shells"], trial["shells"], strict=True):
        np.testing.assert_allclose(old["log_weights"], new["log_weights"], atol=1e-10)
    rows = [r for k, r in book["trials"].items() if k.startswith("L2-")]
    assert tag.panel(rows) == book["L2"]
    for row in rows:
        assert row["early_invariant"] and row["force_off_invariant"]
        assert sum(x["corners"] for x in row["shells"]) == 162
        for d, shell in enumerate(row["shells"]):
            assert shell["first_difference"] is None or shell["first_difference"] >= d
            assert sum(np.exp(shell["log_weights"])) == pytest.approx(1)
