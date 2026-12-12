"""Independent cuts, phase controls and clock checks for both loaded trees."""

from fractions import Fraction as F

import numpy as np
import pytest
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.electric import (
    CHARGE_THIRDS, ElectricField, repair_terms, swap_term,
)
from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import alternating_source as s


def test_every_prefix():
    for n in range(2, 67):
        path, branches = s.source(n)
        assert path == s.PATH[:n]
        assert len(branches) == n
        expected = 6*n-(10 if n % 2 else 5)
        assert s.static_squares(n) == expected
        assert s.offset(n) == F(2*expected+3*(-1)**n, 72)
        assert s.load(n)[1]/s.load(n)[0] == pytest.approx(-np.exp(1j/36))
    for n in (1, 67):
        with pytest.raises(ValueError):
            s.source(n)
    path, arms = s.source()
    with pytest.raises(ValueError):
        s.shutters(path, ((path[1],), *arms[1:]))


@pytest.mark.parametrize("size", (2, 3, 8, 29, 66, "terminated"))
def test_registration_and_current(size):
    w, _ = s.fork.source()
    ends = size == "terminated"
    path, branches = s.terminated() if ends else s.source(size)
    edges = s.links(path, branches)
    labels = s.preparation(path, branches)
    sites = sorted(labels)
    closed = set(sum(s.shutters(path, branches), ()))
    active = {tuple(sorted(e)) for e in edges}
    assert not (active & closed)
    assert active | closed == {tuple(sorted((i, j))) for i in sites
                               for j in w["peers"][i, w["enrolled"][i]]}
    assert len(edges) == len(sites)-1
    d = np.zeros((len(labels), len(edges)), int)
    for k, (x, y) in enumerate(edges):
        d[sites.index(x), k] = 1
        d[sites.index(y), k] = -1
    q = np.array([CHARGE_THIRDS[labels[x]] for x in sites])
    initial = np.rint(np.linalg.solve(d[:-1], q[:-1])).astype(int)
    np.testing.assert_array_equal(d@initial, q)
    reference = dict(zip(edges, map(int, initial), strict=True))
    a, b = path[:2]
    targets = {}
    for term in repair_terms(labels[a], labels[b], reference[a, b]):
        meter = ElectricField(edges, reference)
        meter.apply_term(a, b, term)
        meter.step()
        assert meter.read(a, b) == -meter.read(b, a)
        targets[term.collar, term.left] = tuple(meter.read(*e) for e in edges)
    assert len(targets) == 4
    first = next(t for t in repair_terms(labels[a], labels[b], reference[a, b]) if t.left == s.L)
    meter = ElectricField(edges, reference)
    meter.apply_term(a, b, first)
    totals, _, squares = s.verify(path, branches)
    labels[a], labels[b] = s.L, s.U
    for i, site in enumerate(path):
        meter.step()
        # A stock and every member of its branch form one measured enclosure.
        assert meter.enclosed((site, *branches[i])) == totals[i]-3
        assert meter.enclosed(path) == -3
        assert meter.enclosed(sites) == 0
        assert sum(meter.read(*e)**2 for e in edges) == squares[i]
        if i < 2:
            for (collar, label), readings in targets.items():
                if label == labels[a]:
                    assert tuple(meter.read(*e) for e in edges) == readings
        if i+1 == len(path):
            break
        j = path[i+1]
        write = swap_term(labels[site], labels[j], meter.read(site, j))
        meter.apply_term(site, j, write)
        assert write.flux-write.prior_flux == 3
        labels[site], labels[j] = write.left, write.right


def test_endpoint_work():
    totals, prefix, _ = s.verify(*s.terminated())
    assert totals == (-2, 4, -1, 1, -1, 1, -1, 4, -2)
    assert prefix == (-2, 2, 1, 2, 1, 2, 1, 5)
    assert s.terminated_squares() == (134, 113, 116, 113, 116, 113, 116, 113, 134)
    assert s.terminated_load()[1]/s.terminated_load()[0] == pytest.approx(-np.exp(7j/36))


@pytest.mark.parametrize("route", (s.source, s.terminated))
def test_clock_and_launch(route):
    path, branches = route()
    report = s.report(path, branches)
    energy = np.diag(report["squares"][:2])/36
    flip = np.array([[0, 1], [1, 0]])
    turn = expm(-1j*energy/3)
    born = np.array([-1., 1.])/np.sqrt(2)
    np.testing.assert_allclose(turn@born, s.load() if route == s.source else s.terminated_load())
    for i, n in enumerate((0, 56)):
        state = np.linalg.matrix_power(turn, n+1)@born
        minus = turn@(state-flip@state)/2
        assert report["signed_meters"][i] == pytest.approx(np.linalg.norm(minus)**2)
    for i, gain in enumerate((1, .5)):
        full = expm(-1j*(energy+gain*(np.eye(2)-flip)/2)/3)
        assert report["first_transfer"][i] == pytest.approx(abs(full[1, 0])**2)
    assert report["neutral_dimer"] == pytest.approx(np.sin(1/6)**2)
