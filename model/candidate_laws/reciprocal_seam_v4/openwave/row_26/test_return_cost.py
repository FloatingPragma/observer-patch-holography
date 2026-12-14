"""Return probabilities, positivity and calibration independent of phase choices."""

from fractions import Fraction as F
import json
from math import log, pi

import numpy as np

from . import return_cost as m
from .history_check import compare
from .test_contact_clock import native


def test_blank_and_native():
    saved = json.loads(m.OUT.read_bytes())
    compare(
        m.read(),
        saved,
        (
            "matches",
            "each",
            "complete",
            "blind_odds_1324",
            "blind_contact_action",
            "length_ceiling",
            "action_floor",
            "multiplier_at_three_quarters",
        ),
    )
    a, b = native()
    for key, g in (("A", a), ("BA", b @ a)):
        actual = m.record(g)
        compare(actual, saved["blank"][key], ("matches", "each", "complete"))
        # No colour can cross an edge and return on the open guide.
        diff = np.diff(m.WORDS) != 0
        count = diff[:, ::2].sum(1) if key == "A" else diff.sum(1)
        assert abs(abs(g.diagonal()) ** 2 - 0.5**count).max() < 1e-12
    assert saved["blank"]["undo"] == saved["blank"]["idle"]
    assert saved["blank"]["BA"]["each"][0] == round(m.UNIT * 2 / 3)
    assert saved["blank"]["BA"]["complete"] == round(m.UNIT * 16 / 81)
    group = saved["initial_groups"]
    assert group["count"] == [3, 24, 72, 96, 48]
    assert group["repeats"] == [m.UNIT // 2**i for i in range(5)]
    assert group["length_ceiling"] < 0.035 * m.UNIT
    assert m.limit(1)["length_ceiling"] is None


def test_positive_weight_and_scale():
    assert m.blank_gain.enclosure() > 0
    saved = json.loads(m.OUT.read_bytes())
    assert F(*saved["share"]) * F(5, 9) == F(59, 384)
    assert abs(saved["blind_contact_action"] / m.UNIT - 5 * pi / 6) < 1e-10
    cap = log(2) / (40 * pi)
    assert 0.03590 < cap * 384 / 59 < 0.03591
    assert 20.89 < 0.75 * 59 / 384 / cap < 20.90
    assert saved["with_return_error_001"]["length_ceiling"] < 0.036 * m.UNIT
    assert saved["endpoint_only"]["length_ceiling"] < 0.11 * m.UNIT


def test_ordered_bound_and_signed_escape():
    # The registered order, a positive full turn giving identical records,
    # and a signed phase change which keeps BOTH endpoint maps identical.
    ref, _, layers, _ = m.om.t.j.prepare()
    rho = (ref + m.om.s.st.launch()[0]) / 2
    grid = np.arange(243).reshape((3,) * 5)
    eye = np.eye(243)
    for winding in (0, 1, -1):
        g = eye
        action = 0.0
        for h, layer in enumerate(layers):
            held = g
            for j in (h, h + 2):
                p = (eye - eye[grid.swapaxes(j, j + 1).ravel()]) / 2
                theta = pi / 2 + 2 * pi * winding
                action += theta * np.einsum("ij,ji", g @ rho @ g.conj().T, p).real
                g = (eye + (np.exp(-1j * theta) - 1) * p) @ g
            assert abs(g - layer @ held).max() < 1e-12
        if winding < 0:
            assert action < 0
        else:
            assert action > 59 / 384
