"""Check the signed joint metric against the conditional-angle calculation."""

import json

from flint import arb, ctx
import numpy as np

from . import fixed_label as f
from . import source_arms as arms


def test_enclosures_and_fixed_reports():
    data = f.report()
    assert data == json.loads(f.OUT.read_text())
    forms = dict(arms.observed())[5, 0]
    for r in data["reports"]:
        trial = arms.frozen(forms, r["given_same"], r["given_different"])
        for k in ("scalar", "slope"):
            assert abs(trial[k] - r[k]) < 1e-5


def test_relabel_does_not_change_any_unconditional_probability():
    data = f.src.read()
    with ctx.workprec(128):
        same, diff = f.central(data, data["panels"][2], "0")
        for a, b in ((arb(0), arb(1)), (arb(1) / 4, arb(5) / 8)):
            d = f.joint(same, diff, a, b) + f.joint(same, diff, 1 - a, 1 - b)
            err = d - f.joint(same, diff, 1, 1)
            assert all(
                abs(z.x) < arb("1e-22") and abs(z.d) < arb("1e-22") for z in err.flat
            )
            r, _ = f.curvature(same, diff, a, b)
            inv, _ = f.curvature(same, diff, 1 - a, 1 - b)
            np.testing.assert_allclose(
                [float(r.x), float(r.d)], [float(inv.x), float(inv.d)], rtol=1e-13
            )
