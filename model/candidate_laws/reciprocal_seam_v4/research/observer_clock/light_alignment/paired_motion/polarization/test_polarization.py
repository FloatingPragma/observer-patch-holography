"""Check the winding, occupied charges and response without a stationary input fit."""

from itertools import permutations
from types import SimpleNamespace

import numpy as np
import pytest
from scipy.linalg import expm

from .. import survey
from ..bulk import repeat
from . import angular, experiment, loop, meter, motion, supply, transport


def star():
    sites = [(0, 0, 0)]
    sites.extend((0, h, k) for h in range(-1, 2) for k in range(-1, 2) if h or k)
    sites.extend((a, -a*h, -a*k) for a in (-1, 1) for h in (0, 1) for k in (0, 1))
    x = np.array(sites) @ repeat.BASIS
    i, j = np.zeros(16, int), np.arange(1, 17)
    return SimpleNamespace(positions=x, optics=x, reports=np.arange(17), arrival=.25,
                           edges=np.column_stack((i, j)),
                           count=np.where(np.linalg.norm(x[j], axis=1) < .9, 1, 2))


def test_routes():
    rng = np.random.default_rng(311)
    for n in (2, 4, 8, 32, 128):
        samples = permutations(range(n)) if n <= 4 else [rng.permutation(n) for _ in range(24)]
        for requested in samples:
            last = list(range(n))
            for bit, row in zip(supply.schedule(n), supply.routes(requested), strict=True):
                assert sorted(row) == list(range(n))
                assert all(i ^ j in (0, bit) for i, j in zip(row, last))
                last = row
            assert last == list(requested)
    with pytest.raises(ValueError):
        supply.routes([1, 1])


def test_native_wires():
    result = loop.selection()
    assert result["tied"] == [1, 2]
    base = result["records"][2]
    assert base["add"] == base["remove"] == 3 and base["promote"] == 6
    assert result["records"][1]["initial"] == base["initial"]
    assert result["records"][3]["initial"] == base["initial"]+16
    changed = supply.controls((-2, 1), False)
    assert changed["add"] == 15 and changed["remove"] == 3
    assert changed["promote"] == result["records"][3]["promote"]
    assert all(r["words"] == 56 for r in result["records"].values())
    for i in range(-10, 11):
        assert sum(supply.bill(x) for x in supply.line(i, -1)) == 0
        assert loop.baseline(i+1)-loop.baseline(i) == 8*(i-1)


def test_reference_and_exchange():
    q = loop.three().operator()
    probe = loop.exhaustive(q)
    assert abs(probe["mirror"]) < 1e-12 and probe["mixed"] > .001
    assert probe["connected"] == 1
    assert probe["count"] == 4096
    np.testing.assert_allclose(probe["uniform"], [1/36, 0, 1/36], rtol=0, atol=1e-13)
    for j in (0, 2):
        assert .0232669 < probe["relaxed"][j] < .0232671
        assert .0302581 < probe["shared_tags"][j] < .0302583
    # Compare every two-mode occupied transfer, including both empty and full.
    hop = np.eye(2)[::-1]
    expected = supply.wires.interchange(supply.wires.turns.sparse())
    for j in range(3):
        at = np.array([int(i).bit_count() == j for i in range(4)])
        np.testing.assert_array_equal(expected[np.ix_(at, at)], angular.exterior(hop, j))


def test_paid_source():
    rng = np.random.default_rng(44)
    base = meter.compare((-2, -1), rng, -2)
    for key, price in base["prices"].items():
        a, b = base["returns"][key]["interval"]
        assert a < price < b
        row = base["battery"][key]
        assert row["acceptance"] > 1-1e-12
        assert abs(row["switch"]) < 1e-14 and row["reverse_error"] < 1e-13
    off = meter.compare((-2, 1), rng, -3)
    assert abs(off["battery"]["add"]["switch"]) > .05
    assert abs(off["battery"]["remove"]["switch"]) > .05
    assert off["battery"]["promote"]["acceptance"] > 1-1e-12
    assert abs(meter.native()["prices"][0]-.0405622) < 1e-7


def test_diagonalization_and_spin():
    ports = transport.build(star(), False)
    q = ports.operator()
    gap = supply.price((-2, -1))[1]
    h = transport.hamiltonian(q, (-gap, gap)).toarray()
    eigen, modes = np.linalg.eigh(h)
    n = len(eigen)//2
    assert np.max(abs(eigen+eigen[::-1])) < 1e-13
    np.testing.assert_allclose(eigen[n:n+2], gap, atol=1e-12)
    assert eigen[n+2] > gap+1e-4
    reference = modes[:, :n]
    # One extra occupied orbital. The total end charge changes by exactly one lower.
    extra = np.r_[np.zeros(n), np.ones(n//2), np.zeros(n//2)]/np.sqrt(n//2)
    filled = np.column_stack((reference, extra))
    np.testing.assert_allclose(filled.conj().T @ filled, np.eye(n+1), atol=1e-12)
    assert abs(np.linalg.norm(filled)**2-n-1) < 1e-12
    assert abs(np.trace(filled.conj().T @ h @ filled)-eigen[:n].sum()-gap) < 1e-12
    assert transport.boundary(ports)["idle"][1] > .01
    pulse = angular.experiment(ports, np.random.default_rng(733))
    np.testing.assert_allclose(pulse["order"], 1.)
    np.testing.assert_allclose(pulse["full"], np.tile([1., 0.], (6, 1)), atol=1e-12)
    assert pulse["inactive"] < 1e-12
    assert pulse["selection"][0, 0] > .249 and pulse["bypass"][0] < 1e-12


def test_relative_clocks_against_full_filled_generator():
    ports = transport.build(star(), True)
    q = ports.operator()
    m = supply.price((-2, -1))[1]
    n = q.shape[0]
    h = transport.hamiltonian(q, (-m, m)).toarray()
    v = ports.packet(0)
    # Construct the positive isometry independently from the upper spectral
    # projector by polar decomposition of its projection from the B seats.
    _, vecs = np.linalg.eigh(h)
    pos = vecs[:, n:]
    u, _, vt = np.linalg.svd(pos[n:].conj().T)
    lift = pos @ u @ vt
    x = lift @ v
    ts = np.arange(1, motion.STOP+1)
    rates, wave = motion.interpolate(q, v, ports.limit, ts, m, motion.HELD)
    step = expm(-1j*(h-m*np.eye(2*n)))
    for k in ts:
        x = step @ x
        assert abs(np.vdot(lift @ v, x)-rates[k-1]) < 1e-11
        if k == motion.HELD:
            np.testing.assert_allclose(lift.conj().T @ x, wave, atol=1e-11)
    blank = motion.neutral(q, v, ts)
    rng = np.random.default_rng(83)
    a, b = motion.infer(motion.angle_data(rng, rates, blank))["interval"]
    assert a < m < b
    check = experiment.response(q, ports, m)
    np.testing.assert_allclose(check["inferred"], m, rtol=0, atol=1e-11)


def test_error_and_controls():
    theta = np.linspace(0, motion.BOUND, 1000)
    a, c, b = motion.basis()
    phase = np.outer(theta, np.arange(1, motion.STOP+1))
    assert np.max(abs(theta-np.sin(phase) @ a)) < 1e-8
    assert np.max(abs(theta**2-c-np.cos(phase) @ b)) < 1e-8
    with pytest.raises(ValueError):
        motion.infer(dict(sin=np.zeros(16), cos=np.zeros(16), neutral=np.zeros(16)))
    with pytest.raises(ValueError):
        angular.transfer(np.zeros((2, 2)))


def test_survey_reciprocity():
    data = survey.recover()
    a, b = (transport.build(data, optical) for optical in (True, False))
    assert a.census()["links"] == 56458 and a.census()["complete"] == 933
    np.testing.assert_array_equal(a.targets, b.targets)
    assert loop.components(a.operator()) == 1
    assert loop.components(a.operator(coherent=False)) == 2
