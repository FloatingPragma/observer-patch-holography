"""Reproduce the planned decisions and exercise both alternatives as pole laws."""

import json
from math import log, sqrt

import numpy as np
import pytest

from . import directed as d

DATA = json.loads((d.HERE / "directed.json").read_text())


def test_ordered_pages():
    # Neither the first page nor the order of the two requests may be substituted.
    pages = [[0, 1, -1, -1], [8, -1, 1, -1], [5, 1, -1, -1]]
    assert d.transition(pages) == ((8, 5), (1, -1, 1, -1))
    assert d.transition(pages[::-1]) == ((8, 0), (1, -1, 1, -1))
    pages[-1][-1] = 1
    with pytest.raises(ValueError, match="signed page"):
        d.transition(pages)
    with pytest.raises(ValueError, match="ordered pair"):
        dict(d.readings(DATA["rows"][:-1]))
    with pytest.raises(ValueError, match="Missing"):
        dict(d.readings([[0, 0, 0, 0, 0, 0], *DATA["rows"][1:]]))


def test_directed_book_summary():
    rows = DATA["rows"]
    assert DATA["digest"] == "e37f2956900e4cef8b28da7f5e5ea67d13614f40d115f8d478ccd0ddcb419a1b"
    assert sum(row[2] for row in rows) == 81920
    for _, _, n, r, b, y in rows:
        # R = BY. Each joint sign count is determined by the retained sums.
        for u in (-1, 1):
            for v in (-1, 1):
                count = n + u*b + v*y + u*v*r
                assert count >= 0 and count % 4 == 0
    reports = dict(d.readings(rows))
    assert len(reports) == 734
    assert all(x.covers(x.expected) for x in reports.values())
    controls = [x for x in reports.values() if x.alternative is not None]
    assert len(controls) == 14 and all(not x.covers(x.alternative) for x in controls)
    for pair, n, total in [((5, 8), 2322, -1012), ((8, 5), 2330, -1044)]:
        x = reports[("order", *pair)]
        assert x.mean == total/n
        assert x.width == pytest.approx(sqrt(2*log(29360)/n))


@pytest.mark.parametrize("skew", [True, False])
def test_realizable_alternatives(skew):
    # Rows are previous requests, columns are current requests. The proposed
    # control must work for all 144 combinations, including both signed orders.
    labels = d.AXES + d.OPPOSITES
    signs = np.where(np.asarray(d.TABLE)[np.ix_(labels, labels)] < 3, 1, -1)
    H = signs[:6, :6]
    Q = (np.eye(6) + (H-np.eye(6))/sqrt(5))/2
    T = 2*Q
    if skew:
        a, b = Q[:, d.AXES.index(5)], Q[:, d.AXES.index(8)]
        T = T + np.outer(a, b) - np.outer(b, a)
    np.testing.assert_allclose(T+T.T, 4*Q)
    p = np.abs(T)/(1+sqrt(5))
    poles = np.tile(p, (2, 2))/2
    if not skew:
        for j in range(12):
            opposite = (j+6) % 12
            poles[j, j] += poles[opposite, j]
            poles[opposite, j] = 0
    assert poles.min() >= 0
    np.testing.assert_allclose(poles.sum(axis=0), 1)
    R = signs @ (signs.T*poles)
    np.testing.assert_allclose(R, np.block([[T, -T], [-T, T]]))

    # Enumerate signed observations from integer multiplicities of each pole.
    counts = np.rint(poles*10**7).astype(int)
    R, B = signs @ (signs.T*counts), signs @ counts
    cells = {(i, j): [counts[:, v].sum(), R[u, v], B[u, v], B[v, v]]
             for u, i in enumerate(labels) for v, j in enumerate(labels)}
    reports = dict(d.readings([[i, j, *cells[i, j]] for i, j in d.PAIRS]))
    for key, x in reports.items():
        if key[0] in ("order", "pole"):
            altered = (key[0] == "order") == skew
            assert x.covers(x.alternative if altered else x.expected)
            assert not x.covers(x.expected if altered else x.alternative)
    for j, label in enumerate(labels):
        for k, axis in enumerate(d.AXES):
            for panel in (-1, 1):
                assert reports["p", panel, label, axis].covers(poles[k, j]+poles[k+6, j])
                assert reports["d", panel, label, axis].covers(poles[k, j]-poles[k+6, j])
