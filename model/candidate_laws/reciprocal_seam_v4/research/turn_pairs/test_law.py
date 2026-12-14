"""Audit the active inputs and challenge the interpretation of the lowest line."""

from math import cos, pi

import numpy as np
import pytest

from ...dynamics import RATE
from ..charged_words.words import group
from . import cell, law, prepare, vertex


def test_right_turn_and_all_vertex_prices():
    w = group()
    a = vertex.audit()
    assert a["pairs"] == 60 and a["rank"] == 28 and a["opposite"] == 6
    assert a["one_axis"] == 12 and a["turn_error"] < 1e-12
    assert max(a["right"]["errors"]) < 1e-12
    assert a["weak_price"] > 1 and a["spatial_trace"] < -1 < a["weak_trace"]
    assert abs(a["unrestricted_physical"]) < 1e-12
    for sign in (-1, 1):
        v, _, _ = law.book(sign)
        np.testing.assert_allclose(w.right(w.first) @ v, 1j*sign*v, atol=1e-14)
        np.testing.assert_allclose(v.conj().T @ v, np.eye(30), atol=1e-14)
        np.testing.assert_allclose(w.z @ v, -v, atol=1e-14)
    with pytest.raises(ValueError):
        law.cosets(0)


def test_prices_are_independent_of_port_weights_at_fixed_total_gain():
    w = group()
    v = law.cosets(1)
    light = law.light()
    rng = np.random.default_rng(907)
    prices = []
    for j in vertex.physical():
        delta = v-w.left(j) @ v
        prices.append(delta.conj().T @ delta/2)
    for _ in range(10):
        weights = rng.dirichlet(np.ones(12))
        p = sum(a*b for a, b in zip(weights, prices, strict=True))
        d = np.linalg.eigvalsh(p)
        assert abs(d[0]-(1-cos(pi/5))) < 1e-12
        assert d[2] > d[0]+1e-5
        np.testing.assert_allclose(p @ light, d[0]*light, atol=1e-13)
    lo, hi = vertex.sample()["interval"]
    assert lo < RATE*d[0] < hi


def test_full_gap_no_extra_zero_and_wrong_sign_control():
    r = law.survey()
    assert r["asymmetry"] < 1e-12 and r["pitches"] == 64
    assert r["origin"]["copies"] == 2 and r["next_pitch"] > .39
    assert r["reversed_odd"]["add"] > .54
    assert r["unrestricted"]["copies"] == 4
    m = RATE*(1-cos(pi/5))
    for p in law.grid():
        h = law.operator(p)
        e = np.linalg.eigvalsh(h)
        np.testing.assert_allclose(e, -e[::-1], atol=1e-12)
        assert abs(e[30]**2-m*m-(RATE/3)**2*law.steps(p)) < 1e-12
        assert abs(e[30]-e[31]) < 1e-12
        assert e[32] > e[31]+.01
        assert np.linalg.norm(h-h.conj().T) < 1e-12


@pytest.mark.parametrize("p", ((0, 0, 0), (pi/2, -pi, pi/2), (.1, 1., -.17)))
def test_literal_address_comparisons_and_projection(p):
    for sign in (-1, 1):
        h = law.operator(p, sign=sign)
        np.testing.assert_allclose(h, law.transport(p, sign), atol=1e-13)
        e, x = law.modes(p, sign)
        assert np.linalg.norm(h @ x-e[:, None, None]*x) < 1e-12
        _, v = np.linalg.eigh(h)
        ref = v[:, :30]
        y = prepare.frame(h)[:, 30:]
        assert np.linalg.norm(ref @ ref.conj().T-y @ y.conj().T) < 1e-12


def test_occupied_reference_cost_and_gate_replay():
    s = prepare.survey()
    assert s["residual"] < 1e-11 and s["cost_error"] < 1e-11
    assert s["log_overlap"] < -159 and s["missed"] > 323
    assert -786 < s["work"] < -785
    r = prepare.occupied_replay()
    assert abs(r["success"]-1) < 1e-12 and abs(r["excess"]) < 1e-12
    assert abs(sum(r["changes"])+r["banks"][0]-r["banks"][-1]) < 1e-12
    assert min(r["changes"]) < 0 < max(r["changes"])


def test_reference_phase_for_all_five_stocks():
    for row in cell.audit():
        assert row["error"] < 1e-12 and row["leakage"] < 3e-11
        assert row["mismatched"] > .29
        assert row["without_hold_bell"] < .997
        assert abs(np.linalg.norm(row["phase"])-1) < 1e-12
