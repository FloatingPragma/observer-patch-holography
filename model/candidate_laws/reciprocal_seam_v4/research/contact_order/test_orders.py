"""Calibrations and ways of erasing or mistaking the order response."""

from itertools import product
from math import cos, sin

import numpy as np
import pytest
from scipy.linalg import expm

from ... import cell
from ...dynamics import PHASE_DENOMINATOR, RATE, Sector
from ..internal_charge.contacts import REST, port
from ..internal_charge.tree import OPENINGS, Tree
from . import banks, echo, probe
from .guide import Guide


def split(s):
    v = port(REST, s.dim == 10)
    h = v.conj().T @ (s.h @ v)
    assert np.linalg.norm(s.h @ v-v @ h) < 1e-10
    return (h[0, 0]-h[2, 2]).real/2


@pytest.mark.parametrize("stock,q", ((1, 1), (4, 0), (5, -3)))
def test_native_probability_and_signed_response(stock, q):
    edge = Sector([(0, 1)], {0: stock, 1: 0}, [q])
    p = edge.distribution(1)[(0, stock)]
    step = q*q/PHASE_DENOMINATOR
    for wait in (0, 1, 2):
        u, v = pair = probe.histories(stock, q, wait)
        np.testing.assert_allclose(abs(u[:, 0])**2, [1-p, p], atol=1e-13, rtol=0)
        np.testing.assert_allclose(abs(v[:, 0])**2, [1-p, p], atol=1e-13, rtol=0)
        loss = probe.exact_loss(step, wait)
        assert abs(loss-p*(1-cos(wait*step))) < 1e-14
        assert abs(2*probe.signs(pair)[:, 1].sum()-loss) < 1e-14
        k = probe.contact(pair)
        np.testing.assert_allclose(k[:2, 2:], (loss-1)*np.eye(2), atol=1e-13, rtol=0)
        delta = p*sin(wait*step)
        for sign in (-1, 1):
            np.testing.assert_allclose(probe.quadrature(pair, sign),
                                       (1+sign*delta)*np.eye(2), atol=1e-13, rtol=0)
        table = probe.ports(pair)
        np.testing.assert_allclose(table[:, 0]-table[:, 1], [0., delta], atol=1e-13, rtol=0)
        if stock == 5 and wait == 1:
            assert abs(probe.quadrature(pair, 1, mark=False)[0, 1]) > .04
            assert abs(probe.contact(pair, both=False)[0, 3]) > .04
            # A source that merely matches the total sign probabilities and
            # arrival marginals misses the charge conditioned on the sign.
            fake = np.outer(table.sum(axis=1), table.sum(axis=0))
            assert abs(fake[0, 0]-table[0, 0]) > .01
            for angle in np.linspace(0, 2*np.pi, 33):
                out = u+np.exp(1j*angle)*v @ np.diag([1, -1])
                spill = abs((out.conj().T @ out)[0, 1]/2)
                assert abs(spill-abs(cos(angle)*(u.conj().T @ v)[0, 1])) < 1e-13
        for signed in (True, False):
            s = Guide(Tree(stock=stock), signed=signed, wait=wait)
            assert abs(split(s)-RATE*(delta if signed else 3*loss)) < 1e-12


def test_identical_outer_records_and_altered_hypotheses():
    for signed in (True, False):
        price = split(Guide(Tree(), signed=signed))
        for i, opening in enumerate(OPENINGS):
            t = Tree(split=2, lead=i, opening=opening)
            s = Guide(t, terminal=True, signed=signed)
            assert abs(s.price-(9+i)/12) < 1e-14
            assert abs(split(s)-price) < 1e-12
        for opts in (dict(active=0), dict(wait=0), dict(same=True)):
            assert abs(split(Guide(Tree(), signed=signed, **opts))) < 1e-12
        assert split(Guide(Tree(), signed=signed, wait=2)) > 1.9*price
    assert abs(split(Guide(Tree(), shared=True))) < 1e-12
    negative = Guide(Tree(bias=2), signed=True, terminal=True)
    positive = Guide(Tree(bias=1), signed=True, terminal=True)
    assert split(negative) < 0 < split(positive)
    assert abs(split(negative)+split(positive)) < 1e-12
    with pytest.raises(ValueError):
        banks.occupied(negative)


def test_one_edge_orbits_and_the_priced_five_level_reference():
    for x, y, f in product(range(6), range(6), range(-2, 3)):
        s = Sector([(0, 1)], {0: x, 1: y}, [f])
        direct = expm(-1j*s.hamiltonian)
        plus, minus = [echo.surcharge(s, [0], sign) for sign in (1, -1)]
        assert np.linalg.norm(plus @ direct-direct @ plus) < 1e-12
        assert np.linalg.norm(plus+minus-2*RATE*np.eye(len(plus))) < 1e-12
        assert np.linalg.norm(echo.release(s, 1)-direct) < 1e-12
    for n in (1, 2, 7):
        branches = []
        raw = []
        for x in cell.LABELS:
            s = Sector([(0, 1)], {0: x, 1: 0}, [0])
            _, fields = cell.reference(x)
            ref = np.exp(-1j*n*np.dot(fields, fields)/PHASE_DENOMINATOR)
            branches.append(ref*echo.release(s, n)[:, 0])
            raw.append(ref*echo.release(s, n, echo=False)[:, 0])
        np.testing.assert_allclose(np.array(branches).T, cell.route(n), atol=1e-12, rtol=0)
        assert np.linalg.norm(np.array(raw).T-cell.route(n)) > .01


def test_every_column_through_changes_of_matching():
    s = Sector([(0, 1), (2, 3), (2, 1)], {0: 5, 1: 1, 2: 4, 3: 0}, [-1, 2, 1])
    for n in (1, 2, 7):
        direct = np.column_stack([s.evolve(n, v) for v in np.eye(len(s.words))])
        for sign in (1, -1):
            np.testing.assert_allclose(echo.release(s, n, sign=sign), direct, atol=1e-11, rtol=0)
    path = Sector([(0, 16), (16, 12)], {0: 5, 16: 1, 12: 1}, [-2, -1])
    j = path.words.index((1, 5, 1))
    held = abs(echo.release(path, 4)[j, 0])**2
    raw = abs(echo.release(path, 4, echo=False)[j, 0])**2
    assert abs(held-.82966497) < 1e-8 and abs(raw-.83424446) < 1e-8
