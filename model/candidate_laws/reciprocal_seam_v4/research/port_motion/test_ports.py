"""Cross-check the port action against the geometry and all native chart words."""

from itertools import combinations
from math import sqrt

import numpy as np
import pytest

from ... import charts
from . import controls, ports, release


@pytest.mark.parametrize("side", [0, 1])
def test_faces_projection_and_sign(side):
    n = ports.bearings()
    a, p = ports.prepare(side)
    assert np.allclose(n.T @ n, 4*np.eye(3))
    assert np.array_equal(np.count_nonzero(a, axis=0), np.full(12, 5))
    count = 0
    for i, j, k in combinations(range(12), 3):
        product = a[i, j]*a[j, k]*a[k, i]
        if abs(product) > 0:
            orientation = np.sign(np.linalg.det(n[[i, j, k]]))
            assert abs(product-np.exp(1j*(2*side-1)*orientation*np.pi/10)) < 1e-12
            count += 1
    assert count == 20
    assert np.linalg.norm(p-p.conj().T) < 1e-12
    assert np.linalg.norm(a @ p-sqrt((25+5*sqrt(5))/2)*p) < 1e-12
    assert np.linalg.norm(abs(6*p)**2-(1+n @ n.T)/2) < 1e-12
    x, y, z = [3*p @ (axis[:, None]*p) for axis in n.T]
    for u in (x, y, z):
        assert np.linalg.norm(u @ u-p) < 1e-12
    assert np.linalg.norm(x @ y+y @ x) < 1e-12
    assert np.linalg.norm(x @ y @ z-(2*side-1)*1j*p) < 1e-12


@pytest.mark.parametrize("side", [0, 1])
def test_gauge_and_native_chart_covariance(side):
    n = ports.bearings()
    a, p = ports.prepare(side)
    power = 3-6*side
    unit = np.exp(1j*np.arange(12)**2)
    d = np.diag(unit**power)
    assert np.linalg.norm(ports.links(-power, unit)-d.conj().T @ a @ d) < 1e-12
    # This is an independent covariance check. The replay has no lift table.
    v = np.linalg.eigh(-charts.booked_generators()[:, 3:, 3:])[1][:, :, -1]
    actions = {}
    for perm, _, u in charts.lifts():
        assert np.linalg.norm(n[list(perm)]-n @ u[:3, :3].T) < 1e-12
        z = (v[list(perm)].conj()*(v @ u[3:, 3:].T)).sum(axis=1)
        t = np.eye(12)[:, list(perm)]*z**power
        assert np.linalg.norm(t.conj().T @ t-np.eye(12)) < 1e-12
        assert np.linalg.norm(t @ a-a @ t) < 1e-12
        assert np.linalg.norm(t @ p-p @ t) < 1e-12
        actions.setdefault(tuple(perm), []).append(t @ p)
    assert len(actions) == 60
    assert max(np.linalg.norm(x+y) for x, y in actions.values()) < 1e-12


def test_changed_law_and_detector_controls():
    check = controls.direction()
    assert check["count"] == 720 and check["maximum"] < 1e-12
    rows = controls.alternatives()
    bank, once, bare, opposite = rows["rows"]
    assert [r["multiplicity"] for r in rows["rows"]] == [2, 4, 1, 2]
    assert bare["price"] < .041 < .157 < bank["price"] < .158 < .341 < once["price"]
    assert bank["order"][1] > .012 and max(once["order"][1], bare["order"][1]) < 1e-20
    assert abs(bank["price"]-opposite["price"]) < 1e-12
    assert np.linalg.norm(np.subtract(bank["quadrature"], opposite["quadrature"][::-1])) < 1e-12
    assert rows["bridge"][1] < .82 < .99 < rows["bridge"][0]
    with pytest.raises(ValueError):
        ports.links(.5)


def test_basis_independence_on_the_twelve_preparations():
    for side in range(2):
        _, p = ports.prepare(side)
        for j in range(12):
            q = ports.orders(p, j, np.eye(3))
            assert np.linalg.norm(q[:, :, 0]-np.eye(3)/81) < 1e-12
            assert np.linalg.norm(q[:, :, 1]-(1-np.eye(3))/81) < 1e-12
            assert np.linalg.norm(ports.handed(p, j)-np.eye(2)[1-side]/729) < 1e-12
            assert np.linalg.norm(release.channel(p, j)) == pytest.approx(1)
