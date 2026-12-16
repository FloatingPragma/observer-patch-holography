"""Check the real-field comparison against integer bounds and separate link probes."""

from itertools import product

import networkx as nx
import numpy as np
from scipy.sparse.linalg import splu

from . import loops, recoil, source as s


def test_extreme_and_adjacent_transfers():
    report = loops.run()
    scale = report["divisor"]
    assert (report["owners"], report["seams"], report["faces"]) == (5113, 6789, 1678)
    assert report["resolved"] == 45
    assert min(min(abs(a), abs(b))/scale for a, b in report["adjacent"]) > .000069
    lo, hi = report["rectangle"]
    assert -.01048538 < lo/scale < hi/scale < -.01048536
    assert abs(report["voltage_prediction"]-lo/scale) < 1e-8
    for i, j in product(range(10), range(6)):
        low, high = report["intervals"][i][j]
        assert 0 < low < high < (3+i+j)*scale//12
        assert (high-low)/scale < 2e-15
    a, b = report["intervals"][-1][-1]
    for sharp, prepared in zip(report["sharp"], report["prepared"], strict=True):
        assert abs(sharp["balance"]-153/s.UNIT) < 1e-12
        assert abs(prepared["balance"]-b/scale) < 1e-12
        assert abs(prepared["electric"]-a/scale) < 1e-12
    assert report["sharp"][1]["electric"] < .4
    assert report["sharp"][-1]["electric"] > .8


def test_calibrated_recoil_and_true_bridges():
    panel = recoil.run()
    assert abs(panel["trace"]-panel["rank"]) < 1e-9
    assert panel["max_discrepancy"] < panel["field_allowance"] < 2e-8
    assert sum(len(row["measured"]) for row in panel["records"]) == 208
    for field, row in zip(panel["face_predictions"], panel["records"], strict=True):
        assert .0203 < field < .0271
        assert abs(field-row["forecast"]) < 1e-12
    chart, d, curl = loops.geometry()
    graph = nx.Graph()
    graph.add_edges_from(chart.seams)
    bridges = {chart.index[min(a, b), max(a, b)] for a, b in nx.bridges(graph)}
    assert len(bridges) == panel["bridges"] == 263
    assert set(np.flatnonzero(curl.getnnz(axis=1) == 0)) == bridges
    # An entire local write on an actual bridge is already the minimum.
    unit = np.zeros(len(chart.seams))
    unit[min(bridges)] = 3
    x = splu((d.T @ d).astype(float).tocsc()).solve(d.T @ unit)
    assert np.linalg.norm(d @ x-unit) < 1e-10
    # Adding a circulation around a closed face has a different receipt.
    face = curl[:, 0].toarray().ravel()
    assert max(abs(d.T @ face)) == 0
    assert np.linalg.norm(unit+face) > np.linalg.norm(unit)


def test_one_free_turn_by_face_sums():
    chart, d, _ = loops.geometry()
    field = loops.route(chart, s.positions(None, -3, 9, 5)).astype(float)
    expected = field.copy()
    for area, face in zip(chart.areas, chart.curl, strict=True):
        flux = -loops.H*sum(field[i]*sign for i, sign in face.items())
        for i, sign in face.items():
            expected[i] += loops.H*flux*sign/area
    one = loops.wait(chart, d, field)[1]
    assert abs(expected @ expected/s.UNIT-one["electric"]) < 1e-12
