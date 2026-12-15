"""Check all inventories with independent pair energies and replay the untouched inputs."""

from itertools import combinations
import json

import numpy as np
import pytest

from . import dipole_split as d
from .test_tagged_open import bounds

DATA = json.loads(d.OUT.read_bytes())


@pytest.mark.parametrize("side", "NP")
def test_all_layouts_and_labels(side):
    # 220 possible sets of places, 252 orders of the charges at fixed occupancy.
    mobile = side == "P"
    weak, minority = (4, 5) if mobile else (5, 4)
    labels = []
    for trio in combinations(range(9), 3):
        for j in trio:
            row = np.ones(9, int)
            row[list(trio)] = weak
            row[j] = minority
            labels.append(row)
    locations = np.repeat(list(combinations(range(12), 9)), 252, axis=0)
    labels = np.tile(labels, (220, 1))
    words = np.zeros((55440, 12), int)
    words[np.arange(len(words))[:, None], locations] = labels
    pos, q = d.charge(words)
    np.testing.assert_array_equal(pos, locations + 444)
    np.testing.assert_array_equal(
        q, np.where(labels == 1, 1, np.where(labels == 4, 0, -3))
    )
    groups, stage, wide = d.move(pos, q, side)
    np.testing.assert_array_equal(stage, pos - 10)
    assert wide.min() >= 424 and wide.max() <= 455
    # The ordered charges and hence the shift can be reconstructed on the image.
    c = (q[:, :3].sum(1) - q[:, 6:].sum(1)) * mobile
    np.testing.assert_array_equal(
        wide - c[:, None] - 3 * np.repeat([-1, 0, 1], 3), stage
    )
    assert np.all(np.diff(wide) > 0)
    dip = (q * (wide - stage)).sum(1)
    if mobile:
        assert not dip.any()
    internal = np.zeros(len(pos), int)
    for i, j in combinations(range(9), 2):
        internal -= (
            q[:, i]
            * q[:, j]
            * ((wide[:, j] - wide[:, i]) - (stage[:, j] - stage[:, i]))
        )
    base, centred, final = [d.price(x, q, side) for x in (pos, stage, wide)]
    np.testing.assert_array_equal(centred - base, -90 * mobile)
    np.testing.assert_array_equal(final - centred, internal)
    assert max(base.max(), centred.max(), final.max()) <= 1116
    if mobile:
        lower_middle = (labels[:, 3:6] == 5).any(1)
        upper_at_end = (labels[:, 3:6] == 4).sum(1) != 2
        np.testing.assert_array_equal(internal < 0, lower_middle & upper_at_end)
        assert (internal[~lower_middle] >= 6).all()
        assert (internal[lower_middle & ~upper_at_end] == 0).all()
    else:
        assert internal.min() == 6

    bare = d.price(wide - c[:, None], q, side) - centred
    for rec in DATA[side]["tagged"]:
        matches = (groups == rec["charge"]).all(1)
        assert matches.any()
        assert (internal[matches] == rec["rungs"]).all()
        assert (dip[matches] == rec["dipole_change"]).all()
        raw = [33, -12, -21] if mobile else [15, 6, 15]
        assert (bare[matches] == raw[rec["minority"] - 1]).all()
    # Equal displacement on the two centre-minority events, including the spare hole.
    middle = (groups == DATA[side]["tagged"][1]["charge"]).all(1)
    for hole in range(444, 448):
        mask = (
            middle
            & (words[:, hole - 444] == 0)
            & (words[:, 4] == 0)
            & (words[:, 8] == 0)
        )
        assert mask.sum() == 27
        assert (wide[mask, 3:6] == [439, 440, 441]).all()
        assert (wide[mask, 6:] == [446, 447, 448]).all()
        assert (wide[mask, :3] == [k - 13 for k in range(444, 448) if k != hole]).all()


@pytest.mark.parametrize("side", "NP")
def test_replay_and_means(side):
    ref = DATA[side]
    prior = json.loads(d.OUT.with_name("gap_gradient.json").read_bytes())
    assert DATA["manifest"] == prior["manifest"]
    homes, slots = d.launch.n.chart()
    assert DATA["holders"] == homes[424:] and max(slots[423:]) <= 4
    fresh = d.run(side, slots)
    for key in ("histogram", "tagged"):
        for row, expected in zip(fresh[key], ref[key], strict=True):
            for field in row:
                np.testing.assert_allclose(
                    row[field],
                    expected[field],
                    atol=int(field in ("frequency", "weak_centre")),
                    rtol=0,
                )
    for row, old in zip(
        ref["tagged"], prior[side]["strokes"][0]["minority"], strict=True
    ):
        for key in ("frequency", "weak_centre"):
            np.testing.assert_allclose(row[key], old[key], atol=1, rtol=0)
    f = ref["tagged"][1]
    assert bounds(f["frequency"])[0] - 4e-8 > (0.001 if side == "N" else 0.000131)
    assert bounds(f["weak_centre"])[0] - 4e-8 > (
        0.0000106 if side == "N" else 0.0000060
    )
    rungs = np.array([r["rungs"] for r in ref["histogram"]])
    freq = np.array([r["frequency"] for r in ref["histogram"]])
    np.testing.assert_allclose(freq.sum(0), 10**12, atol=4, rtol=0)
    stage = -90 if side == "P" else 0
    assert fresh["stage_rungs"] == ref["stage_rungs"] == [stage]
    for key, offset in (("mean_open", 0), ("mean_including_stage", stage)):
        np.testing.assert_allclose(fresh[key], ref[key], rtol=0, atol=1)
        np.testing.assert_allclose(
            (rungs + offset) @ freq / 108, ref[key], rtol=0, atol=5
        )
    low, high = bounds(ref["mean_open"])
    if side == "N":
        assert not (rungs < 0).any()
        assert 0.15237 < low - 4e-8 < high + 4e-8 < 0.16142
    else:
        assert 0.02030 < low - 4e-8 < high + 4e-8 < 0.09302
        low, high = bounds(freq[rungs < 0].sum(0))
        assert 0.11133 < low - 8e-8 < high + 8e-8 < 0.41298


def test_coherent_sign_change_on_tagged_p():
    # Fix the phase convention directly. At phase ±(4+3i)/5 the expectation
    # times 10 is 5(a+b) ± [8x+6y−7(a+b)] for pilot readings a,b,x,y.
    np.testing.assert_allclose(
        d.t.f.cuts.s.probes(),
        np.column_stack((np.eye(2), np.array([[1, 1], [1, 1j]]) / np.sqrt(2))),
    )

    def ten(row, sign):
        a, b, x, y = row["frequency"]
        return 5 * (a + b) + sign * (8 * x + 6 * y - 7 * (a + b))

    for sign in (-1, 1):
        z = sum(r["rungs"] * ten(r, sign) for r in DATA["P"]["tagged"])
        assert sign * z > (4 if sign < 0 else 590) * 10**6 * 108 * 10
