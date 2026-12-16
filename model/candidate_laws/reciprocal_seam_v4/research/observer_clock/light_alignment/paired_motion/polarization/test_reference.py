"""Distinguish a stored charge, a common phase and a change of winding."""

import json

import numpy as np
from scipy.linalg import expm

from ......openwave.rest_reference import wait_meter
from . import loop, supply


def test_common_price_on_native_guides():
    # The 108 original registrations, with their own writes and orientations.
    sg = wait_meter.sg
    data = json.loads(sg.INPUT.read_bytes())
    assert data["manifest"] == sg.PIN and data["packet_sha256"] == sg.SOURCE
    seen = set()
    for src in data["sources"]:
        for arm in src["settings"]:
            guide = sg.guide(src, arm)
            sign = -1 if arm["pattern"] == "balanced" else 1
            base = wait_meter.panel(guide, sign)
            common = wait_meter.panel(guide, sign, all_times=6/108)
            active = wait_meter.panel(guide, sign, active=.006)
            for key in ("transfer", "left", "right", "reverse"):
                assert abs(common[key]-base[key]) < 2e-13
            assert abs(common["first_contact"]-base["first_contact"]) < 2e-12
            assert abs(active["first_contact"]-base["first_contact"]-.006) < 2e-12
            seen.add((src["group"], src["entry"], arm["pattern"], arm["f"]))
    assert len(seen) == 108


def test_common_price_against_store():
    # An equal superposition in a sector of fixed total inventory.
    # Rows count array and store lowers for reference, addition,
    # withdrawal and promotion respectively. Use both signed readings.
    occupied = np.array([[2, 1], [3, 0], [1, 2], [2, 1]])
    compare = np.array([1., 1j])/np.sqrt(2)

    def port(array, store):
        base = np.array([0., 1/36, 1/36, 1/18])
        h = base+occupied @ np.array([array, store])
        return np.array([abs(compare @ expm(-6j*np.diag(h[[0, i]]))
                             @ np.ones(2)/np.sqrt(2))**2 for i in (1, 2, 3)])

    # compare is the detector bra of the store clock.
    fee = 1/108
    np.testing.assert_allclose(port(fee, fee), port(0., 0.), atol=1e-14, rtol=0)
    np.testing.assert_allclose(port(fee, 0.), port(0., -fee), atol=1e-14, rtol=0)
    np.testing.assert_allclose(port(fee, 0.), (1+np.sin(6*np.array([4, 2, 6])/108))/2,
                               atol=1e-14, rtol=0)


def test_closed_current():
    # The traversal a -> A -> B -> b -> a through three vacancies
    # returns its stock, with the opposite readings at the other ends.
    for p in (1, 2):
        def oriented(k):
            return np.array([-k, 2-k, 3-k, 1-k])

        for stock, step in ((5, -3), (1, 1)):
            word = [stock, 0, 0, 0]
            updated = []
            for i, flux in enumerate(oriented(p)):
                j = (i+1) % 4
                term = supply.swap_term(word[i], word[j], int(flux))
                word[i], word[j] = term.left, term.right
                updated.append(term.flux)
            assert word == [stock, 0, 0, 0]
            np.testing.assert_array_equal(updated, oriented(p+step))
        for k in (*range(-6, 0), *range(1, 7)):
            field = loop.baseline(p+3*k)-loop.baseline(p)
            for a in range(2):
                for b in range(2):
                    assert field+18*k*(b-a) >= 6*abs(k)


def test_cheaper_charge_if_both_tag_settings_can_change():
    # Independent comparison using the uniform singular values and
    # a variational state on two flipped loops, including the filled sea.
    q = loop.three().operator().toarray()
    n = len(q)
    m = 1/36
    even = -np.hypot(m, np.linalg.svd(q, compute_uv=False)).sum()
    d = np.full(n, m)
    d[[2, 5]] *= -1
    h = np.block([[-np.diag(d), q.conj().T], [q, np.diag(d)]])
    _, orbitals = np.linalg.eigh(h)
    for count in (n-1, n+1):
        v = orbitals[:, :count]
        np.testing.assert_allclose(v.conj().T @ v, np.eye(count), rtol=0, atol=1e-13)
        price = np.trace(v.conj().T @ h @ v).real-even
        assert .0232669 < price < .0232671 < m
