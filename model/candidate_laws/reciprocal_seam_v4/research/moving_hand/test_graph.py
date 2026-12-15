"""Check the charged graph without selecting its low modes for propagation."""

from math import asin, cos, pi, sqrt

import numpy as np
import pytest
from scipy.linalg import expm

from ...dynamics import RATE, Sector
from ..electric_source.source import charge
from ..fixed_flight import circuit, training
from ..port_motion import ports
from . import exposure, forecast, graph


def test_native_dimer_and_priority_control():
    dimer = Sector([(0, 1)], {0: 1, 1: 2}, (0,))
    for n in (1, forecast.LONG):
        assert np.linalg.norm(dimer.evolve(n)-forecast.neutral(n)[:, 0]) < 1e-10
    chain = Sector([(0, 1), (1, 2)], {0: 1, 1: 2, 2: 2}, (0, 0))
    alt = expm(-1j*chain.hamiltonian) @ chain.launch()
    assert abs(chain.evolve(1)[-1]) < 1e-12
    assert abs(alt[-1])**2 > .05


def test_compressed_guide_and_each_price():
    for side in range(2):
        guide = circuit.route(side).toarray()[:48].reshape(48, 16, 48)
        for k in range(16):
            u = graph.lanes(side, k)
            assert np.max(abs(u-u.conj().transpose(0, 2, 1))) < 1e-13
            assert np.max(abs(abs(u).sum(axis=1)-1)) < 1e-13
            phase = np.exp(2j*pi*k*np.arange(16)/16)
            old = np.einsum("ijk,j->ik", guide, phase)
            assert np.linalg.norm(RATE*u.sum(axis=0)/5-old) < 1e-12
        h = graph.generator(graph.edges(graph.lanes(side, 0)))
        assert h.shape == (30720, 30720)
        assert np.all(np.diff(h.indptr) == 4)
        assert np.max(abs(h.diagonal()-3*RATE)) < 1e-13
        assert np.max(abs(abs(h.data)/RATE-np.round(abs(h.data)/RATE))) < 1e-13


def test_full_propagation_with_individual_cap_edges():
    """A 20-count amplitude wraps the hand. Include arbitrary launch components."""
    rng = np.random.default_rng(1663)
    y = rng.normal(size=24)+1j*rng.normal(size=24)
    y /= np.linalg.norm(y)
    for side in range(2):
        gates = graph.lanes(side, 3)
        path = graph.rim(3 if side else -3)
        x = graph.direct(graph.edges(gates, path=path), y, 20)
        expect = np.zeros(48, complex)
        for _, u, output in graph.branches(gates, y[:, None], path.prod()):
            expect += expm(-20j*graph.ring(u))[0, 0]*output[:, 0]
        assert np.linalg.norm(x[:48]-expect) < 1e-11
        assert abs(np.linalg.norm(x)-1) < 1e-11


def test_angular_launch_and_all_charged_singles():
    for side, y, _ in training.source():
        p = ports.prepare(side)[1]
        a = np.r_[p[:, 0], p[:, 0]]/sqrt(2*p[0, 0].real)
        assert np.linalg.norm(y-np.outer(a, a.conj() @ y)) < 3e-8
        for stock in (1, 2, 3, 5):
            q = charge((-1)**side*stock)
            for i in range(12):
                assert abs(graph.rim(q, i).prod()-1j**q) < 1e-12
            a = ports.links(q)
            if stock != 5:
                assert np.max(abs(a @ a).sum(axis=1)) < 16.76
            x = np.concatenate([abs(np.linalg.eigvalsh(
                graph.lanes(side, k, stock=stock).mean(axis=0))) for k in range(16)])
            assert max(x) < .45
            if stock == 5:
                r = 1-sqrt((1+1/sqrt(5))/2)
                assert abs(min(x)-5*r/32) < 1e-12
                assert np.count_nonzero(x < min(x)+1e-10) == 4
            else:
                assert min(x) > .05


def test_unseen_addresses_and_paid_park():
    for side in range(2):
        gates = graph.lanes(side, 0)
        for twist in (1j, 1.):
            a = graph.dark(gates, twist=twist)
            h = graph.generator(graph.edges(gates, twist))
            energy = np.linalg.eigvalsh(graph.ring(twist))[0]
            assert np.linalg.norm(h @ a-energy*a) < 1e-12
            assert np.linalg.norm(a[:48]) < 1e-12
            assert energy-exposure.PARK == pytest.approx(.00567278 if twist == 1j else 0,
                                                         abs=1e-8)
        parked = graph.lanes(side, 0, parked=True)
        assert not np.any(parked.mean(axis=0))
        assert abs(exposure.PARK-np.linalg.eigvalsh(graph.ring(1.))[0]) < 1e-13


def test_each_folded_branch_and_filter_tails():
    for x in np.linspace(-.45, .45, 37):
        for phi in (asin(x), pi-asin(x)):
            e = np.linalg.eigvalsh(graph.ring(np.exp(1j*phi)))
            r = [sqrt(3+2*sqrt(2)*cos((phi+2*pi*j)/10)) for j in range(10)]
            assert np.max(abs(e-RATE*np.sort([3+s*v for s in (-1, 1) for v in r]))) < 1e-13
    def price(angle):
        return RATE*(1+sqrt(2)-sqrt(3+2*sqrt(2)*cos(angle/10)))
    assert price(.32) < .00024
    assert price(pi-.32) > .018 and price(pi) > .022 and price(2*pi-.32) > .05
    assert 5/32*np.hypot(.15, 2) < np.sin(.32)
