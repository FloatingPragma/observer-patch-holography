"""Check the supplied source, full electric copies and two independent price reads."""

from itertools import pairwise, product
from math import pi, sqrt

import networkx as nx
import numpy as np
import pytest
from scipy.linalg import expm

from ..... import charts
from .. import transfer
from . import fringes as fr, sampling, separation, source as s


@pytest.fixture(scope="module")
def links():
    return s.waves.wiring(False)


def near(x, y, tol=1e-12):
    np.testing.assert_allclose(x, y, atol=tol, rtol=0)


def test_pulse_and_dual():
    pulse = s.gate()
    near(pulse.conj().T @ pulse, np.eye(6))
    near(abs(pulse[:, 0])**2, [.5]+[.1]*5)
    near(s.gate(-s.RATE) @ pulse, np.eye(6))
    # Erase the deterministic link dressing to check the representation.
    pair = np.eye(5).ravel()/sqrt(5)
    for h in charts.booked_generators():
        near((np.kron(h, np.eye(5))-np.kron(np.eye(5), h.conj())) @ pair, 0)
    wrong = [np.linalg.norm(np.kron(u, u) @ pair-pair)
             for u in (charts.pulse(j, .37) for j in charts.PORTS)]
    assert max(wrong) > .1
    # A parked store makes the two alternatives orthogonal on charged labels.
    for f in s.FIELDS:
        for q in s.CHARGES:
            level = s.RUNG
            fields = list(s.connector(f))
            initial = sum(x*x for x in fields)+level
            for j, payment in enumerate(s.payments(f, q)):
                fields[j] += q
                level -= payment
                assert initial == sum(x*x for x in fields)+level
                assert 0 <= level <= 2*s.RUNG


def test_every_placement(links):
    assert len(set(s.LEFT+s.RIGHT+s.JOIN[1:-1])) == 18
    for f in s.FIELDS:
        blank = s.blank(f)
        outside = s.exterior(links, blank)
        assert not s.divergence(blank | outside)
        if f is not None:
            unbalanced = dict(blank)
            unbalanced[1194, 1197] += 1
            with pytest.raises(ValueError):
                s.exterior(links, unbalanced)
        else:
            assert not outside
        for q in set(s.CHARGES):
            for i, j in product(range(10), range(6)):
                active = s.positions(f, q, i, j)
                assert s.divergence(active | outside) == (
                    {s.LEFT[i]: q, s.RIGHT[j]: -q} if q else {})
                delta = sum(v*v-blank[e]**2 for e, v in active.items())
                accounted = sum(s.payments(f, q))/s.UNIT
                for arm, pos in enumerate((i, j)):
                    accounted += s.transport(f, q, arm, None)[pos, pos]
                near(delta/s.UNIT, accounted)
    assert len({s.booking(links, f)["exterior_sha256"] for f in s.FIELDS}) == 5


def test_no_change_to_ordinary_release(links):
    for f in s.FIELDS:
        for side, path in enumerate(s.ARM):
            order = tuple(sorted(pairwise(path), key=links.__getitem__))
            sign = 1-2*side
            ordinary = s.waves.short.Sector(order, {j: 5*(j == path[0]) for j in path},
                                           [sign*s.blank(f)[e] for e in order])
            ix = np.argsort([path.index(ordinary.owners[w.index(5)]) for w in ordinary.words])
            base = sum(s.blank(f)[e]**2 for e in order)/s.UNIT
            assert len(ordinary.layers) == 2
            for visit, layer in enumerate(ordinary.layers):
                h = ordinary._generator(layer)[np.ix_(ix, ix)]
                near(h-base*np.eye(len(path)), s.transport(f, -3, side, visit))
        if f is not None:
            native = transfer.build(links, f)
            for k in (.04, .125, pi):
                ray, _ = transfer.branch(*native.contact(), k, -1)
                for side, arm in enumerate(s.ARM):
                    cells = len(arm)//2
                    launch = np.kron(np.exp(1j*(pi+k)*np.arange(cells)), ray)/sqrt(cells)
                    h, g = (s.transport(f, -3, side, j) for j in (0, 1))
                    arrival = expm(-1j*g) @ expm(-1j*h) @ launch
                    lo, hi = np.linalg.eigvalsh(h[:2, :2])
                    tap = arrival[2:4]
                    bill = cells*np.vdot(tap, h[2:4, 2:4] @ tap).real-lo
                    native_bill = transfer.episode(native, k, -1)["source"]
                    near(bill, native_bill)
                    if k == pi:
                        near(bill, 0.)
                        assert abs(np.vdot(launch, arrival))**2 < 1-1e-7
                    assert hi > lo


@pytest.mark.parametrize("f", s.FIELDS)
def test_meter_and_empty_control(f):
    panel = fr.measure(f)
    assert panel["held_error"] < 1e-12
    for j, key in enumerate(("left", "right")):
        row, price = panel["work"][j], panel[key]
        near(row["net"], price["low"])
        near(row["net"], row["field"]+row["exchange"])
        near(row["debit"], s.RATE)
        near(row["store"][0]+row["store"][2], 1)
        near(price["centre"], s.RATE+price["tilt"])
        if f is not None:
            assert np.sign(price["low"]) == np.sign(2*f+3)
    on = fr.trace(f, 4, "left")
    near(fr.trace(f, 4, "left", angle=pi/8), on)
    near(fr.trace(f, 4, "left", extra=(.125, -.125)), on)
    near(fr.trace(f, 4, "left", extra=(.125, .125)), on*np.exp(-.25j*np.arange(5)))
    frozen = fr.trace(f, 4, "left", free_store=False)
    near(frozen, on*np.exp(-1j*np.arange(5)*sum(s.payments(f, -3))/s.UNIT))
    copied = fr.detector(fr.words(f, []), copied=True)
    with pytest.raises(ValueError):
        fr.read(copied, copied)
    with pytest.raises(ValueError):
        fr.prices(np.ones(3), np.ones(3))


def test_opposite_charges_and_no_charge():
    # The neutral upper is the bright, zero-cost low port.
    for field in (-1, 0):
        off = fr.trace(field, 3, "off", tag=4)
        one = fr.trace(field, 3, "left", tag=4)
        near(fr.prices(one, off)["low"], 0.)
        # A phase blind to the tag cannot distinguish a reflected bias by the gap.
        direct, reflected = (fr.measure(x)["left"] for x in (field, -3-field))
        near(direct["half_gap"], reflected["half_gap"])
        near(direct["low"]-reflected["low"], 2*direct["tilt"])


def test_network_bound(links):
    graph = nx.Graph()
    graph.add_edges_from(links)
    rows = separation.run()["rows"]
    assert len(rows) == 60
    for item in rows:
        a, b = item["holders"]
        assert nx.shortest_path_length(graph, a, b) == item["full"]
        assert 9*item["full"] <= item["square_cost"] == 9*item["restricted"]
    assert rows[-1]["square_cost"] == 153
    # Three paths carrying one third each evade the stronger residue bound.
    split = {(0, i): -1 for i in (1, 2, 3)} | {(i, 4): -1 for i in (1, 2, 3)}
    with pytest.raises(ValueError, match="residue"):
        separation.certificate(split, {0: 0, 1: 1, 2: 1, 3: 1, 4: 2}, 0, 4)


def test_finite_frequency_signs():
    record = sampling.run()
    m, n = record["frequencies"], record["trials"]
    assert 2*m*np.exp(-2*n*record["error"]**2) < .00100001
    assert sum(len(row["counts"]) for row in record["cases"]) == m
    for row in record["cases"]:
        side = 0 if row["root"] == s.LEFT[0] else 1
        exact = fr.harvest(row["field"], side)["net"]
        for key in ("phase", "work"):
            lo, hi = row[key]
            assert lo < exact < hi and lo*hi > 0
