"""Checks with the direct scalar calculation and a blind-label control."""

import json
import numpy as np
from flint import arb, ctx
from . import source_bounds as b


def test_source_enclosure():
    assert b.report() == json.loads(b.OUT.read_text())


def test_direct_calculation_and_hidden_arm():
    data = b.read()
    assert data["frequency_cut"] == 12
    with ctx.workprec(128):
        for panel in data["panels"]:
            expected = panel["stops"]["12"]
            q, _ = b.curvature(data, panel, "0")
            assert abs(q.x - arb(expected["scalar"])) < arb("0.0005")
            assert abs(q.d - arb(expected["derivative"])) < arb("0.0005")
        zero = dict(panel, frequencies=2 * panel["frequencies"][:1])
        with np.testing.assert_raises(np.linalg.LinAlgError):
            b.curvature(data, zero, "0")
