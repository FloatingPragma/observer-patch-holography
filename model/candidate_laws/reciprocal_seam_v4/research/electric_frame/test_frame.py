"""Audit charge recovery, multiplicities and the unselected spin comparison."""

from math import cos, pi

import numpy as np
import pytest

from ... import cell
from ...dynamics import RATE
from ..charged_words.words import N, group
from ..turn_pairs import law
from . import axis, baseline, contact, exchange, impulse, supply


def test_terminal_charge_and_coherence_are_distinct():
    w = group()
    q = np.diag(cell.Q)
    s = axis.read()
    assert s["single_max"] == 9 and s["resolving"] == 54
    assert s["margin"] > 2*s["error"] and s["residual"] < s["error"]
    assert sorted(j for row in s["orbits"] for j in row) == list(range(N))
    for k, row in enumerate(s["orbits"]):
        y = w.charts[row[0]]
        for j in row:
            x = w.charts[j]
            assert s["labels"][j] == k
            assert np.linalg.norm(x @ q @ x.conj().T-y @ q @ y.conj().T) < 1e-11
    for j, k in enumerate(axis.fixed()):
        r = axis.return_test(k, 5)
        z = 1j**j
        np.testing.assert_allclose(r["terminal"], [(1+z.real)/2, (1+z.imag)/2], atol=1e-11)
        assert abs(r["restore"]-1) < 1e-11 and r["field"][-1] < 1e-20
        if j:
            assert max(r["field"]) > .07
            assert max(abs(np.subtract(r["marked"], r["terminal"]))) > .4
    with pytest.raises(ValueError):
        axis.identify(np.ones((2, 2)), np.ones(2), .01)


def test_cut_character_and_native_control():
    w = group()
    assert w.table[axis.fixed()[1], axis.fixed()[1]] == w.central
    for j in range(4):
        assert abs(contact.tick(j)-(-1j)**j) < 1e-12
    for i, q in zip(cell.LABELS, cell.Q, strict=True):
        assert abs(contact.phase(i, "cut")-(-1j)**int(q)) < 1e-12
        if i <= 3:
            np.testing.assert_allclose(contact.price(i), contact.price(1))
    np.testing.assert_allclose(contact.price(5, "word"), contact.price(5), atol=1e-12)
    assert np.linalg.norm(contact.price(1, "word")-contact.price(3, "word")) > 1
    assert abs(contact.report(label=4)["minimum"]) < 1e-12
    assert abs(contact.report(label=4, mechanism="word")["minimum"]) > .14
    assert contact.report(command=False)["dimension"] == N
    assert contact.report(mechanism="none")["central"] == pytest.approx(1.)


def test_full_release_selects_the_closing_sector():
    w = group()
    r = contact.compare()
    assert r["projector"] < 1e-11 and r["error"] < 1e-11
    x = r["cut"][-1]
    assert x["dimension"] == 2 and x["next"] > .54
    assert x["central"] == pytest.approx(-1)
    np.testing.assert_allclose(x["right"], [0, 1], atol=1e-12)
    np.testing.assert_allclose(r["reverse"]["right"], [0, -1], atol=1e-12)
    a = contact.alignment()
    assert np.linalg.norm(w.right(axis.fixed()[1]) @ a-1j*a) < 1e-12
    m = RATE*(1-cos(pi/5))
    for p in law.grid():
        e = np.linalg.eigvalsh(contact.release(p))
        np.testing.assert_allclose(e, -e[::-1], atol=1e-12)
        assert e[N] >= m-1e-12
        if np.any(p):
            assert e[N] > m+.2
    assert np.linalg.eigvalsh(contact.release((pi,)*3))[0] < -2


def test_actual_material_echo_and_two_preparations():
    d = exchange.donors()
    assert d["sign"] == pytest.approx(-1.)
    assert d["bills"] == [9, 18, 27, 18, 9, 0]
    assert exchange.donors(True)["sign"] == pytest.approx(1.)
    x, _ = impulse.cool()
    v, _ = supply.experiment(16, 1024)
    assert abs(np.vdot(x, v))**2 > 1-2e-10
    assert exchange.compare(x, v) > 1-2e-10
    assert exchange.compare(x, x.conj()) == pytest.approx(.5)
    assert exchange.compare(np.eye(N)[0], np.eye(N)[0]) == pytest.approx(.5)
    w = group()
    rates = [np.vdot(x, 1j*w.left(j) @ x).real for j in (w.first, w.second, w.third)]
    np.testing.assert_allclose(rates, [-.5, -cos(pi/5), -cos(2*pi/5)], atol=1e-10)


def test_five_input_registration_including_the_marked_control():
    for t in (1, 2):
        got, gram, error = baseline.columns(t)
        np.testing.assert_allclose(got, cell.route(t), atol=1e-12)
        np.testing.assert_allclose(gram, 1, atol=1e-12)
        assert error < 1e-11
    a = baseline.table()
    b = baseline.table(False)
    assert a["checked"] == 904320 and a["maximum"] < 5e-12
    assert a["success"]+a["refused"]+a["missed"] == pytest.approx(1.)
    assert a["ranks"]["rank"] == b["ranks"]["rank"] == [9, 10, 12]
    assert b["maximum"] > .036 and b["bell"] < .9
