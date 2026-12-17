"""Replay the received joint words using integer swaps and no class at 12."""

import json
from itertools import product
from math import log

import numpy as np
import pytest

from . import rim_budget as t


def independently(mat):
    # Multiply every sign projector by two. B is a single overall
    # phase on a fixed pair of signs and cancels in a probability.
    groups = json.loads(t.bins.OUT.read_bytes())["bins"]
    labels = np.zeros(8, dtype=np.int64)
    equal = odd = 0
    for i, bits in enumerate(product(range(2), repeat=5)):
        b = np.eye(20, dtype=np.int64)
        for j, bit in zip((1, 3, 0, 2, 4), bits, strict=True):
            ix = t.n.swap(j).real.argmax(axis=1)
            b = b + (1 - 2 * bit) * b[ix]
        # The signed transformations are real. The imaginary part of
        # the input is antisymmetric and has no contribution.
        diag = np.diag(b @ mat @ b.T)
        for w, prob in zip(t.n.WORDS, diag, strict=True):
            same = int(w[0] == w[1])
            odd += prob * bits[2]
            equal += prob * same
            c = next(j for j, group in enumerate(groups) if i in group)
            place = [0, 4, 6, 7][c]
            if c < 2:
                place += int(w[0] == 4)
            if c == 0 and not same and not bits[-1]:
                place += 2
            labels[place] += prob
    return labels, (equal, odd)


def test_fixed_register_and_both_directions():
    saved = json.loads((t.HERE / "rim_budget.json").read_bytes())
    for key, x in t.launches().items():
        r = saved["trials"][key]
        mat = t.SCALE * np.eye(20, dtype=np.int64) + 20 * x.real.astype(np.int64)
        y, ends = independently(mat)
        assert y.tolist() == r["eight_numerators"]
        assert list(ends) == r["end_equal_odd_numerators"]
        q = np.trace(t.n.Q @ x).real / t.SCALE
        assert q * 9 / 40 == r["blind_forecast"]["relative_loss"]
        assert r["excess_if_class_reweighted_nats"] <= 0
        a = t.observe(x)
        assert np.array_equal(a[0], y) and a[1] == ends


def test_coverage_margins_and_no_signal_control():
    d = t.make()["trials"]
    a, c = d["plus_F"], d["matched_control"]
    assert 0.00012279 < a["interior_only_margin_after_short_chords_nats"] < 0.00012280
    assert a["blind_forecast"]["area_ratio_upper_if_calibrated"] < 0.999774
    assert a["blind_forecast"]["remaining_relative_margin"] > 0.00022605
    assert d["minus_F"]["blind_forecast"]["remaining_relative_margin"] < 0
    assert c["interior_gain_nats"] < -0.00025
    assert c["blind_forecast"]["relative_loss"] == 0
    assert c["mean_log_count_nats"] == pytest.approx(1.25 * log(2))


def test_seven_bit_letter_on_every_arm():
    # Pull each exterior effect back using the separate panel calculation.
    _, effects = t.blind_bins.panel()
    for key, mat in t.launches().items():
        a, _, both = t.observe(mat)
        ref = np.einsum("aij,ji->a", effects, t.SCALE * t.n.ID + 20 * mat)
        np.testing.assert_array_equal(both.sum(0), 1024 * ref)
        np.testing.assert_array_equal(both.sum(1), np.add.reduceat(a, [0, 4, 6, 7]))
        if key == "blank":
            assert sorted(both.flat)[-8:] == [1024 * t.DEN // 8] * 8


def test_three_equal_volume_alternatives():
    from flint import fmpz_mat
    from scipy.integrate import quad

    record = t.make()["range_test"]
    gram = fmpz_mat(record["twice_gram"])
    assert gram.rank() == 2
    assert gram[0, 0] * gram[1, 1] - gram[0, 1] ** 2 == 3
    for m in record["metrics"]:
        a = m["amplitude"]

        def sphere(u, a=a):
            def factor(mu):
                return 1 + a * u**4 * (1 - 9 * u**2 / 7) * mu**2

            assert factor(0) == 1 and factor(1) > 0
            return u**2 * quad(factor, 0, 1)[0]

        assert 3 * quad(sphere, 0, 1)[0] == pytest.approx(1)
        assert sphere(1) == pytest.approx(m["area_ratio"])
        assert m["polar_transverse_ratio"] ** 2 == pytest.approx(1 - 2 * a / 7)
    assert (
        min(np.diff([m["polar_transverse_ratio"] for m in record["metrics"]])) > 0.0005
    )
