"""Falsify the reduction on any pitch or any of the competing charge readings."""

from itertools import product
from math import hypot, pi

import numpy as np
import pytest

from ... import charts
from ...dynamics import RATE
from ..charged_ring import frames, spin
from ..internal_charge.contacts import REST, SIDE, SITES, port
from ..internal_charge.occupied import band
from . import fringes, identity
from .bank import Bank, settings
from .release import Release, X, detector


@pytest.mark.parametrize("stock", (1, 4, 5))
def test_full_pitch_blocks_and_orthogonal_complement(stock):
    s = Release(stock=stock, fork=True, full=True)
    a, lines, g = settings(s)
    h = s.q**2/216
    assert abs(lines[0]*lines[1]-h**2) < 1e-14
    assert abs(lines[1]-lines[0]-2*g) < 1e-14
    centre = fringes.reference(s)
    for q in product(2*pi*np.arange(SIDE)/SIDE, repeat=3):
        both = []
        for heavy, d in enumerate(lines):
            v = detector(s, q, a, heavy)
            both.append(v)
            b = band(np.array(q)*(-1 if heavy else 1), d, g)
            assert np.linalg.norm(s.h @ v-v @ (b+centre*np.eye(4))) < 1e-12
            k = sum(1-np.cos(q))**2+np.sin(q) @ np.sin(q)
            assert np.linalg.norm(b @ b-(d*d+g*g*k)*np.eye(4)) < 1e-12
            assert (k == 0) == (q == REST)
        w = np.column_stack(both)
        assert np.linalg.norm(w.conj().T @ w-np.eye(8)) < 1e-12
    route = np.linalg.eigvalsh(spin.energy())
    assert route[2]-route[0] > 9 > hypot(lines[1], 6*g)
    if stock == 4:
        with pytest.raises(ValueError, match="isolated"):
            Bank(s)


def test_stock_sign_and_spatial_sign_are_independent():
    material, spatial = identity.returns()
    assert np.linalg.norm(material-np.diag([1, 1, 1, -1, -1])) < 1e-12
    assert np.linalg.norm(spatial+np.eye(10)) < 1e-12
    # Compare against both booked lifts, without pulsing across charges.
    found = 0
    for p, _, u in charts.lifts():
        if p in frames.frames()[0]:
            assert np.linalg.norm(u @ u-material) < 1e-12
            r = frames.turn(p, u)
            assert np.linalg.norm(r @ r-spatial) < 1e-12
            found += 1
    assert found == 6
    with pytest.raises(ValueError):
        identity.signs(charts.vertex(0))


def test_each_missing_record_admits_a_cheaper_alternative():
    result = identity.alternatives()
    tests = result["comparisons"]
    one = tests["lower"]
    assert one["records"] == (-3, -1, -1)
    assert tests["tied"] == one
    for slot, name in enumerate(("neutral", "colours", "with_neutral")):
        other = tests[name]
        diff = np.array(one["records"]) != other["records"]
        assert np.array_equal(diff, np.arange(3) == slot)
        assert other["floor"] < one["floor"]
    for c, n, k in product(range(-12, 13), range(-4, 5), range(-4, 5)):
        report = identity.compare(result["inputs"], (0, 0, c, n, k))
        if report["records"] == one["records"]:
            assert k % 2 == 1 and report["floor"] >= one["floor"]


def test_all_occupied_signs_exchange_and_electric_bills():
    s = Release(full=True, fork=True)
    b = Bank(s)
    _, (d, _), _ = settings(s)
    signs = b.turns()
    for j in (0, 1):
        scale = b.weigh(j)
        for key, row in scale.items():
            n = row["count"]-256
            assert row["count"]+row["parked"] == 257
            assert row["charge"] == -3*n and row["width"] < 1e-10
            assert abs(signs[key]-(-1)**n) < 1e-11
            base = n*(fringes.reference(s)-s.stores[j])
            route = row["work"][-1]-scale["ref"]["work"][-1]
            assert abs(row["raw"]+route-base-abs(n)*d) < 1e-10
    for j in range(3):
        result = b.exchange(j)
        assert abs(result["aligned"]+1) < 1e-10 and abs(result["opposite"]) < 1e-10
    distribution = np.array(Bank(Release(fork=True)).spread()).sum(axis=(1, 2))
    assert np.min(distribution) > -1e-12
    assert np.max(abs(distribution.sum(axis=1)-1)) < 1e-12
    assert distribution[0, 0] > .89 and distribution[2, 0] < .033


def test_comparison_phase_and_equal_gain_matter():
    base = Release(fork=True)
    for changed in (Release(fork=True, neutral=.99*RATE),
                    Release(fork=True, lower=X),
                    Release(fork=True, mark=False)):
        q = (pi/2, 0., 0.)
        x = np.kron(np.eye(4), port(q)[:2*SITES, :2])
        assert np.linalg.norm(x.conj().T @ ((changed.h-base.h) @ x)) > .01
        with pytest.raises(ValueError):
            fringes.read(fringes.rates(changed), 1e-10)
