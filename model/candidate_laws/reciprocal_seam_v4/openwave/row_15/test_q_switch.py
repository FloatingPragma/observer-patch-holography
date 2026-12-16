"""Direct six-word tests with neither rejected nor intervening charge reads."""

import json
from fractions import Fraction as F
from math import pi, sqrt

import numpy as np

from ..row_26 import q_generator as field
from . import q_switch as qs

ATOL = 3e-14


def check_interval(x, bounds):
    lwr, upr = map(float, bounds)
    assert lwr - ATOL <= x <= upr + ATOL


def test_stored_enclosures():
    data = qs.report()
    assert json.loads(qs.OUT.read_text()) == json.loads(json.dumps(data, default=str))
    lo, hi = data["log_difference"]
    assert F("0.00106062") < lo <= hi < F("0.00106066")


def test_pulled_price_and_matched_launches():
    _, _, panel, ids = field.q.apparatus()
    assert [panel.fluxes[j] for j in ids] == [
        (1, -2, 2),
        (1, -2, -2),
        (1, 2, 2),
        (1, 2, -2),
    ]
    eye = np.eye(6)
    bc, x, y = [eye[p] for p in panel.swaps]
    flux = np.asarray(panel.fluxes)
    z = np.diag(-flux[:, 1] / 2)
    t = np.diag(flux[:, 2] / 2)
    keep = np.ix_(ids, ids)
    y1, y2 = 1j * x @ z, 1j * y @ t
    # The second visit on a sharp switch word is a separate resonant turn.
    u = ((eye + 1j * x) @ (eye + 1j * y)) / 2
    for diag, pulled in [(z, -y1), (t, -y2), (z @ t, y1 @ y2)]:
        assert np.array_equal((u.conj().T @ diag @ u)[keep], pulled[keep])

    ad, ac, bd, bc_word = ids
    stay = [panel.evolve(1, eye[j])[j] for j in [ac, bd]]
    r = (stay[0] * stay[1].conjugate()).real
    h = r / (1 + r)
    result = qs.report()
    check_interval(r, result["stay_overlap"])
    check_interval(h, result["weight_even"])

    def difference(stop):
        delta = np.zeros((6, 6), dtype=complex)
        for a, b, weight, sign in [(ad, bc_word, h, 1), (ac, bd, 1 - h, -1)]:
            for arm in [1, -1]:
                v = panel.evolve(stop, (eye[a] + arm * sign * eye[b]) / sqrt(2))
                delta += weight * arm * np.outer(v, v.conj())
        return delta

    initial, switch, end = map(difference, range(3))
    for delta in initial, switch:
        assert np.max(abs(delta.diagonal())) < ATOL
    # Spectral laws on separate copies, via the first six moments.
    electric = np.diag(panel.electric)
    before = electric + pi / 4 * (eye - bc)
    after = electric + pi / 4 * (2 * eye - x - y)
    for delta, gen in [
        (initial, before),
        (switch, before),
        (switch, after),
        (end, after),
    ]:
        for n in range(6):
            assert abs(np.trace(delta @ np.linalg.matrix_power(gen / 2, n))) < ATOL
    for delta in switch, end:
        for signs in [eye, x, y, x @ y]:
            assert (
                np.max(
                    abs(np.diag(delta @ signs)[[j for j in range(6) if j not in ids]])
                )
                < ATOL
            )
            assert abs(np.trace(delta @ signs)) < ATOL

    work = eye + bc - x - y
    for n in (1, 2):
        assert abs(np.trace(switch @ np.linalg.matrix_power(work, n))) < ATOL
    check_interval(
        np.trace(switch @ work @ work @ work).real,
        result["noncommuting_cubic_difference_over_g3"],
    )
    diagonal = end.diagonal().real
    np.testing.assert_allclose(diagonal[ids], [-h, h, h, -h], atol=ATOL, rtol=0)
    for link in flux.T:
        for reading in set(link):
            assert abs(diagonal[link == reading].sum()) < ATOL
    check_interval(
        diagonal @ (flux[:, 1] * flux[:, 2]),
        result["terminal_E_AB_times_E_CD_difference"],
    )
    prices = field.report()["words"]
    for side in (0, 1):
        bound = sum(
            diagonal[j] * float(prices[w][side if diagonal[j] > 0 else 1 - side])
            for j, w in zip(ids, field.q.NAMES, strict=True)
        )
        check_interval(bound, result["log_difference"])
    # Unread sharp intermediate word measurement erases all contrast.
    assert np.max(abs((u @ np.diag(switch.diagonal()) @ u.conj().T).diagonal())) < ATOL
