"""Spatial, total occupation and stock controls on the trivalent internal graph."""

from collections import Counter
from math import cos, pi

import numpy as np
import pytest

from ... import cell, charts
from ...dynamics import RATE
from ..charged_words.words import group
from ..electric_frame import baseline
from . import controls, exact, graph, sites, source

M = 2*RATE*(1-cos(pi/5))


def test_all_mixed_circuits_and_other_lift():
    report = graph.audit()
    assert report["smaller"] == dict(orders={1: 1, 2: 15, 3: 20, 5: 24},
                                      two_flips={4: 15, 6: 30, 10: 60}, largest=10)
    rows = report["layouts"]
    assert Counter(r["order"] for r in rows) == {3: 4, 5: 4, 2: 4}
    for r in rows:
        assert r["degrees"] == [3] and r["edges"] == 90
        assert r["components"] == (6 if r["order"] == 2 else 1)
        assert r["ground"] == 2*r["components"]
        assert r["planar"] == (r["order"] != 5)
        assert r["minimum"] == pytest.approx(M)
    assert .23 < report["other_lift"] < .24
    assert len(exact.all_layouts()) == 8
    for r in exact.all_layouts():
        assert r["trace"] == 2*r["denominator"]
    with pytest.raises(ValueError):
        exact.check(next(k for k, s in graph.choices().items() if s == 2))
    with pytest.raises(ValueError):
        graph.contacts(hand=0)


def test_native_word_and_all_rotations_on_the_same_slots():
    w = group()
    p, b = graph.contacts()
    h = graph.price()
    assert np.array_equal(np.linalg.matrix_power(p, 5), -graph.I)
    assert np.array_equal(b @ b, graph.I)
    assert np.array_equal(sites.local().toarray(), h)
    for j in range(len(w.table)):
        a = graph.generator(j, left=True)
        assert np.array_equal(a @ p, p @ a)
        assert np.array_equal(a @ b, b @ a)
        assert np.array_equal(a @ graph.generator(w.central, left=True), -a)
    for j in (w.first, w.second, w.third):
        a = graph.generator(j, left=True)
        assert np.array_equal(a @ a, -graph.I)
    np.testing.assert_allclose(graph.price(hand=-1), h.conj())
    assert np.array_equal(graph.price(label=4), h)
    for j in (1, 2, 3):
        c = graph.price(label=j)
        assert np.linalg.norm(c @ np.ones(graph.N)) < 1e-12
        assert np.array_equal(c, graph.price(label=1))
    assert np.allclose(w.charts[w.central], np.diag([1, 1, 1, -1, -1]))
    for a in charts.booked_generators():
        assert np.linalg.norm(a @ w.charts[w.central]-w.charts[w.central] @ a) < 1e-12


def test_source_and_exchange_without_selecting_a_spin_direction():
    x, prep = source.prepare()
    assert abs(prep["kept"]+sum(prep["rejected"])-1) < 1e-12
    assert prep["kept"] == pytest.approx(1/30)
    assert np.linalg.norm(graph.price() @ x-M*x) < 1e-10
    assert np.linalg.norm(graph.pieces()[1] @ x) < 1e-11
    r = source.audit()
    np.testing.assert_allclose(r["spin"], [-.5, -cos(pi/5), -cos(2*pi/5)], atol=1e-10)
    assert r["exchange"] == pytest.approx(1.)
    assert r["distinct"] == pytest.approx(.5)
    assert r["bare"] < 1e-12
    assert r["bridge"] < 1e-12
    s = controls.representation()
    assert s["words"] == 120
    assert max(s["outside"], s["character"], s["determinant"]) < 1e-10
    assert s["spatial"] > 1.61 and s["weak"] < -.61


def test_held_stocks_and_echo_control():
    for label in cell.LABELS:
        assert np.array_equal(controls.reverse(label)+graph.price(label=label), 6*RATE*graph.I)
    for t in (1, 2, 3):
        active, gram, error = baseline.columns(t, False, price=lambda j: graph.price(label=j),
                                               second=controls.reverse)
        np.testing.assert_allclose(active, cell.route(t), atol=1e-12)
        np.testing.assert_allclose(gram, 1, atol=1e-12)
        assert error < 1e-11
    res = controls.audit()
    for name in ("complete", "echo"):
        r = res[name]
        assert r["checked"] == 904320 and r["maximum"] < 1e-11
        assert r["success"]+r["missed"]+r["refused"] == pytest.approx(1.)
        assert r["ranks"]["rank"] == res["unsorted"]["ranks"]["rank"]
    assert res["unsorted"]["maximum"] > .11
    assert abs(res["neutral"]["bare"]-res["neutral"]["upper"]) < 1e-12
    for sign, row in zip((1, -1), res["shifted"], strict=True):
        assert row["work"] == pytest.approx(M+sign/36)
    assert res["donors"]["sign"] == pytest.approx(-1.)
    a, b = res["layers"]
    assert .83 < a["returned"] < .84 and .74 < b["returned"] < .75
    assert a["final"] > M and b["final"] > M
