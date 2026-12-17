"""Retest the world positions, complete components and a colliding origin."""

import json
from collections import Counter

import numpy as np
import pytest

from . import field_sites as f


def test_twelve_full_components():
    cases = f.cases()
    assert [c["keys"][0] for c in cases] == [
        1512738930,
        1573534081,
        1511355748,
        1576438400,
        1898363753,
        1512331892,
        1512510501,
        1513408016,
        1513828853,
        1514104166,
        1576626790,
        1912450341,
    ]
    assert sum(len(c["ext"]["keys"]) for c in cases) == 40
    assert Counter((c["tag_charge"], c["bg"]) for c in cases) == {
        (1, 0): 7,
        (1, -3): 3,
        (-3, 0): 1,
        (0, -3): 1,
    }
    assert Counter(tuple(c["ranks"]) for c in cases) == {(2,) * 4: 7, (1,) * 4: 5}
    assert [i for i, c in enumerate(cases) if all(c["steady"])] == [0]
    for c in cases:
        active = np.asarray(c["edges"])
        assert active.sum() == 2 * (len(c["keys"]) - 1)
        assert np.all(np.asarray(c["E"])[active] == 0)
        assert np.array_equal(active | c["blocked"], np.asarray(c["slots"]) > 0)
    assert cases[0]["t"][0][0] == 8008
    assert sorted(np.asarray(cases[0]["slots"])[cases[0]["edges"]]) == [19, 19, 22, 22]


def test_exterior_single_breaks_completeness():
    data = json.loads(f.FILE.read_bytes())
    w = data["cases"][0]["ext"]
    # A single instead of a double would make one more release link eligible.
    w["L"][0] = w["offers"][0][9] = 1
    h = data["material"][str(w["keys"][0])]
    h[1] = h[1][:2] + "01" + h[1][4:]
    with pytest.raises(AssertionError):
        f.verify(data)


def test_independent_projection_and_stream_control():
    data = json.loads(f.FILE.read_bytes())
    rows = f.receipts(data)
    v = np.frombuffer(
        b"".join(bytes.fromhex(r[7]) for r in rows.values()), f.stream.ROW
    )
    payload = f.verify(data)
    assert len(payload["views"]) == 28
    for j, chart in enumerate(f._charts(v)):
        assert chart.tolist() == [payload["views"][7 * j][n] for n in rows]
    assert np.all(f.multiplicities(rows, [v[:1], v[1:]]) == 1)
    # Different name and same clocks and ports. Origins alone would miss the alias.
    extra = v[:1].copy()
    extra["k"] = max(rows) + 1
    assert int(extra[0]["k"]) not in rows
    assert np.array_equal(
        (f.multiplicities(rows, [v, extra]) == 2).sum(axis=1), [1] * 4
    )
