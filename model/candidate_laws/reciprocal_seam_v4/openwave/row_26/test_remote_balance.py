"""Independent coefficient, precision and hidden-circulation checks."""

from fractions import Fraction as F
from itertools import product
import json

import pytest

from . import remote_balance as rb


def test_affine_pilots_and_resolution():
    report = json.loads(rb.OUT.read_text())
    assert report == rb.report()
    assert (
        report["manifest"]
        == "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47"
    )
    for j in (0, 1):
        assert len({row[j] for row in report["rows"]}) == 12
    # Origin and two basis inputs fix the affine map for each sharp source choice.
    for d in (0, 1):
        for t, u in ((0, 0), (1, 0), (0, 1)):
            trace, _ = rb.replay(t, u, d)
            p, q = (trace[k][1] - trace[k][0] for k in "PQ")
            assert 9 * p == -13 + 4 * d - 13 * t + 4 * u
            assert 9 * q == 31 + 2 * d + 21 * t + 5 * u
            assert trace["BK"] == [
                -2 - t - 2 * u,
                -1 - F(5, 3) * u + F(8, 9) * (1 - d),
                t - u + F(50, 27) * (1 - d),
                t + 2 * (1 - d),
            ]
            for a, b in product((F(-1, 19), F(1, 19)), repeat=2):
                assert rb.infer(p + a, q + b)[:3] == (d, t, u)
    with pytest.raises(ValueError):
        rb.infer(-1 + F(1, 17), F(11, 3))


def test_pull_back_hidden_turns():
    # Evaluate the difference by propagating the *readers* back to the 50 launch faces.
    bs = rb.bs
    panel, _, _, _, _ = bs.prepare(0)
    chart, homes = panel.chart, panel.faces["homes"]
    faces = [chart.index[bs.pw.iw.wave.link(i, j)] for i, j, *_ in bs.TURNS]
    assert len(set(faces)) == len(faces) == 50

    def response(edge):
        return [
            sum(row.get(f, 0) * a for f, a in zip(faces, rb.EXTRA, strict=True))
            for row in chart.series(edge, 3)
        ]

    base, alt = json.loads(rb.OUT.read_text())["control"]
    for tag in ("P", "Q", "GA", "CD", "EH", "BK", "AB", "BC"):
        edge = (
            tuple(panel.reg["panels"][tag]["tap"])
            if tag in ("P", "Q")
            else tuple(homes[k] for k in tag)
        )
        shift = response(edge)
        assert shift == [F(b) - F(a) for a, b in zip(base[tag], alt[tag], strict=True)]
        assert shift == [0, 0, -F(tag in ("BK", "AB"), 81), 0]
    ids = [homes[k] for k in bs.fr.pw.ORDER]
    for i, j, *_ in panel.reg["edges"]:
        assert response((ids[i], ids[j]))[0] == 0
    assert F(alt["field_if_moved"]) - F(base["field_if_moved"]) == F(1, 8748)
