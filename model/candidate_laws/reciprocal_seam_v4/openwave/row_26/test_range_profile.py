"""Enclose the hidden mixture, minimality and decoder independently of colour sampling."""

from itertools import combinations
import json

from flint import acb, arb, arb_mat, ctx, fmpz_mat
import numpy as np

from . import range_profile as rp, probe_rank
from .test_path_precision import cycle, position_effects

cp = rp.cp


def exact_changes():
    # Common denominator of F and W from the integer witnesses, R=W-F.
    scale = 6528
    raw = json.loads(cp.cb.INPUTS.read_bytes())["directions"]
    cols = cp.directions()
    ys = np.round(cols * scale)
    assert np.max(abs(ys - cols * scale)) < 1e-8
    assert all(scale % raw[k]["denominator"] == 0 for k in ("F", "W"))
    assert np.max(abs(np.trace(ys, axis1=1, axis2=2))) == 0
    assert np.array_equal(ys, ys.conj().transpose(0, 2, 1))
    packed = cp.cb.flat(ys)
    basis = cp.cb.matched().transpose()
    assert packed.rank() == basis.rank() == 4
    assert fmpz_mat(packed.tolist() + basis.tolist()).rank() == 4
    targets = cp.cb.flat([cp.cb.P[2], cp.cb.P[1], cp.cb.Q], 128)
    assert targets * packed.transpose() == 64 * scale * fmpz_mat(
        [[2, 0, 0, 0], [0, 1, 0, 0], [4, 4, 0, 0]]
    )
    # Strict positivity at both signs by the Frobenius bound.
    for row in packed.tolist()[:3]:
        assert 400 * sum(k * k for k in row) < (4096 * scale) ** 2
    return packed, scale


def test_intervals():
    rows = json.loads(rp.OUT.read_bytes())
    packed, scale = exact_changes()
    s, _, start, loc = cp.guide.open_guide(cp.guide.registration()["1235"], [3], [1])
    seats = [np.flatnonzero(x == 1).tolist() for x in loc.T]
    with ctx.workprec(192):
        rates = arb_mat(rp.squares(2 + 2 / arb(5).sqrt()))
        state = [[acb(int(a)) for a in row] for row in start.real]
        gates = list(probe_rank.updates(s))
        slopes = {}
        for t in range(1, 7):
            state = cycle(state, [gates[(t - 1) % 3]])
            if t < 4:
                continue
            matrix = rates * (
                probe_rank.project(position_effects(state, seats), packed) / scale
            )
            for i, row in enumerate(matrix.tolist(), 3):
                assert row[-1].contains(0)  # analytic complement symmetry
                slopes[i, t] = row[:3]
        # Through five writes either origin gives proportional contrasts.
        for t in (4, 5):
            for a, b in zip(slopes[3, t], slopes[4, t], strict=True):
                assert (b - (rates[0, 0] - 1) * a).contains(0)
        panel = [slopes[k] for k in rp.PANEL]
        for a, b in combinations(panel, 2):
            assert abs(arb_mat([a, b, [2, 2, 0]]).det()) > 4
        target = arb_mat([[1, 0, 0], [0, arb(1) / 2, 0], [2, 2, 0], panel[-1]])
        system = arb_mat(panel[:3])
        assert system.det() < -13
        decoder = target * system.inv()
        for i, expected in enumerate(rows["decoder_c_b_Q_hold"]):
            for j, k in enumerate(expected):
                assert abs(decoder[i, j] - arb(k)) < arb("1e-12")
        assert sum(abs(decoder[2, j]) for j in range(3)) < arb("19.018")
        assert sum(abs(decoder[3, j]) for j in range(3)) < arb(".579")
        mix = arb_mat([panel[1], panel[2], [1, 1, 0]])
        assert mix.det() > 102
        raw = mix.solve(arb_mat([[0], [0], [1]]))
        weights = raw / sum(raw.entries())
        for a, b in zip(weights.entries(), rows["weights_F_R_V0"], strict=True):
            assert a > arb(".005") and abs(a - arb(b)) < arb("1e-13")
        held = arb_mat(panel) * weights / 2048
        assert held[0, 0] < arb("-.0000643") and held[3, 0] < arb("-.0000158")
        assert (weights[0, 0] + weights[1, 0]) / 1024 > arb(".0009715")


def test_pooled_panel():
    data = rp.report()
    saved = json.loads(rp.OUT.read_bytes())
    for key in ("names", "manifest", "panel"):
        assert data[key] == saved[key]
    for key in ("decoder_c_b_Q_hold", "gains", "weights_F_R_V0"):
        np.testing.assert_allclose(data[key], saved[key], atol=1e-11, rtol=0)
    for arm, measure in data["records"].items():
        for key, line in measure.items():
            np.testing.assert_allclose(
                line, saved["records"][arm][key], atol=1e-12, rtol=0
            )
    np.testing.assert_allclose(data["records"]["lottery"]["panel"][1:3], 0, atol=1e-14)
