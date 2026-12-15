"""Receipt, forward-control and sign checks for the terminal statistic."""

import json

from flint import arb, ctx

from . import spot_bounds as b


def test_outward_enclosures():
    assert b.report() == json.loads(b.OUT.read_text())


def test_direct_metric_and_reverse_source_labels():
    data = b.read()
    assert data["site_order"] == "ABCDEFGHI" and data["terminal_cut"] == 16
    with ctx.workprec(128):
        for panel in data["results"]:
            flipped = dict(panel, frequencies=panel["frequencies"][::-1])
            for merged, name in enumerate(["full", "merged"]):
                q = b.curvature(data, panel, merged, "0")
                rev = b.curvature(data, flipped, merged, "0")
                assert abs(q.x - arb(panel[name]["scalar"])) < arb("1e-7")
                assert abs(q.d - arb(panel[name]["derivative"])) < arb("1e-7")
                assert (rev.x - q.x).contains(0)
                assert (rev.d + q.d).contains(0)
