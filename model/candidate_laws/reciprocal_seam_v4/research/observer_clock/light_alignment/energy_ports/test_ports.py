"""Check the infinite-mode formulas on explicit charged and detector spaces."""

from fractions import Fraction as F

import numpy as np
import pytest
from scipy.linalg import expm

from ..joined import sector
from ..joint_price import bath
from . import cloud, experiment, limits, reader


def small():
    # A three-contact control, one retained oscillator, two different spin rotations.
    edges = np.array([[0, 1], [1, 2], [0, 2]])
    turns = np.array([[[0, 1j], [1j, 0]], [[0, 1], [-1, 0]], [[1, 0], [0, -1]]])
    data = sector.Survey(edges, np.arange(3), turns, 0, .1)
    theta = np.array([.37])
    alpha = np.array([[.2], [-.13], [.08]])
    size = 10
    width = 2*size
    down = np.diag(np.sqrt(np.arange(1, size)), 1)
    price = np.kron(np.diag(np.repeat([.19, .23, .17], 2)), np.eye(size))
    field = np.kron(np.eye(6), theta[0]*down.T @ down)
    rows = [np.sqrt(price+field)]
    for k, (a, b) in enumerate(edges):
        step = expm(alpha[k, 0]*(down.T-down))
        row = np.zeros((width, 3*width), dtype=complex)
        row[:, a*width:(a+1)*width] = -np.kron(turns[k], step)
        row[:, b*width:(b+1)*width] = np.eye(width)
        rows.append(np.sqrt(bath.G)*row)
    j = np.vstack(rows)
    return data, alpha, theta, size, price, field, j


def test_excited_column():
    data, alpha, theta, size, price, field, j = small()
    rng = np.random.default_rng(2026120113)
    v = rng.normal(size=6)+1j*rng.normal(size=6)
    v /= np.linalg.norm(v)
    col = cloud.response(data, theta, alpha, v)
    h = j.conj().T @ j
    vacuum = np.zeros(len(h), dtype=complex)
    vacuum[::size] = v
    direction = h @ vacuum
    direction[::size] = 0
    assert np.linalg.norm(direction) == pytest.approx(col.norm, abs=1e-12)
    direction /= np.linalg.norm(direction)
    prob = (abs(direction.reshape(3, -1))**2).sum(axis=1)
    np.testing.assert_allclose(col.population, prob, atol=1e-12, rtol=0)
    assert np.vdot(direction, field @ direction).real == pytest.approx(col.field, abs=1e-12)
    kinetic = h-price-field
    assert np.vdot(direction, kinetic @ direction).real == pytest.approx(col.hopping, abs=1e-12)
    mixture = cloud.choose(col, kinetic[::size, ::size], v, price.diagonal()[::2*size])
    pair = np.column_stack((vacuum, direction))
    _, spin = np.linalg.eigh(pair.conj().T @ h @ pair)
    assert spin[1, 0]/spin[0, 0] == pytest.approx(mixture, abs=1e-12)


def test_pulse_and_reversal():
    data, _, _, size, _, _, j = small()
    h = j.conj().T @ j
    n = len(h)
    drive = np.block([[np.zeros_like(h), j.conj().T], [j, np.zeros((len(j), len(j)))]])
    energy, states = np.linalg.eigh(h)
    iso = (j @ states/np.sqrt(energy)) @ states.conj().T
    # Compare both coherent and dephased records for the same registered input.
    psi = states[:, 0]
    start = np.r_[psi, np.zeros(len(j))]
    transfer = expm(-1j*drive)
    taps = [(np.linalg.matrix_power(transfer, k) @ start)[n:] for k in (2, 3, 4)]
    p, _, fourth = [np.linalg.norm(t)**2 for t in taps]
    assert p == pytest.approx(np.sin(2*np.sqrt(energy[0]))**2)
    assert fourth == pytest.approx(4*p*(1-p))
    forward = np.linalg.matrix_power(transfer, 3)[n:, :n]
    erased = abs(forward.T)**2
    assert (erased @ abs(taps[1])**2).sum() < np.linalg.norm(forward.conj().T @ taps[1])**2
    points = np.array([-1., 0., 1.])
    a, b = data.edges.T
    x = np.repeat(np.r_[points, (points[a]+points[b])/2], 2*size)
    f = (states*np.sin(3*np.sqrt(energy))) @ states.conj().T
    for q in (0., .125, -.125):
        phase = np.exp(1j*q*x)
        recovered = forward.conj().T @ (phase*taps[1])
        predicted = f @ iso.conj().T @ (phase*(iso @ f @ psi))
        np.testing.assert_allclose(recovered, predicted, atol=1e-13, rtol=0)
        if q == 0:
            np.testing.assert_allclose(recovered, np.sin(3*np.sqrt(energy[0]))**2*psi,
                                       atol=1e-13, rtol=0)
    # A stock fee at fixed detector settings changes the work and leaves the taps.
    assert abs(p-np.sin(2*np.sqrt(energy[0]+.01))**2) > .001


def test_certificates_and_meter():
    for half in (False, True):
        m = limits.meter(half)
        assert m["two_low"] > m["links_only"] and m["four_shortfall"] < F(53, 10000)
        s = np.linspace(float(m["floor"]), float(m["credit"]), 47)
        p = np.sin(2*np.sqrt(s))**2
        y = np.sin(4*np.sqrt(s))**2
        for sl in (slice(None), [0, -1], [5]):
            count = 10**8
            observed = reader.infer(round(count*np.mean(p[sl])), count, half)
            for key, value in (("mean", s[sl]), ("four", y[sl])):
                a, b = observed[key]
                assert a <= np.mean(value) <= b
        with pytest.raises(ValueError):
            reader.infer(0, 10000, half)
        for pulse in (False, True):
            for balanced in (False, True):
                row = limits.bound(half, 3, balanced, pulse)
                assert row["gap"] > F(96, 1000)
                assert row["positive_mass_floor"] > m["credit"]
                assert row["range_bound"] < F(94, 100)
        assert limits.bound(half, 1)["gap"] > 0
        e = float(m["floor"])
        assert reader.score(e, None, half) == 0
        assert reader.score(e, np.hypot(e, .125), half) > 0
        assert reader.score(e, e, half) < 0
    assert limits.bound(False, 1, pulse=True)["gap"] is None


def test_registered_ports():
    result = experiment.experiment()
    assert result["active"] == 5111 and result["cycles"] == result["modes"] == 1677
    assert set(result["controls"]) == {12, 18}
    for arm in result["controls"].values():
        assert abs(arm["energy"]-.17291874) < 1e-8
        assert abs(arm["two"]-.54620580) < 1e-8 and abs(arm["four"]-.99146010) < 1e-8
        assert arm["sample"]["compatible"] and 0 < arm["kinetic_tag"] < arm["two"]
        a, b = arm["sample"]["forecast"]["mean"]
        assert a < arm["energy"] < b and b-a < .0031
        for key in ("corners", "electric"):
            middle, split = arm[key]["midpoint"], arm[key]["endpoints"]
            movement = arm[key]["motion"]
            assert movement["drift"] < 1e-10
            assert min(movement["recovery"]) > .8
            assert min(movement["spread"]) > 6*max(movement["gain"])
            assert min(movement["change"]) > .00002
            assert min(movement["scale"]) > 6.4 and np.ptp(movement["scale"]) > .15
            first = np.linalg.norm(movement["first"], axis=1)
            assert min(first) > .0106 and max(first) < .0177
            assert .995 < middle["normalized"]["recovery"] < .996
            assert .805 < middle["pulse"]["recovery"] < .807
            for setting in ("normalized", "pulse"):
                assert middle[setting]["recovery"]-split[setting]["recovery"] > .00002
                assert 9.5 < middle[setting]["inertia"] < 10
    field = result["field"]
    assert -.035 < field["mixing"] < -.034
    for name, run in field["reference"].items():
        full = run["full"]
        assert full["upper"] < .21299 < .2138 < full["vacuum"]
        assert full["separation"] > .00186
        a, b, c, common = full["offers"]
        assert a["original"] > .025 and a["vacuum_refuses"] == (name != "volume")
        assert (b["original"] > .00028) == (name == "volume")
        assert c["mixture"] == 0 and c["vacuum_refuses"]
        assert common["vacuum_refuses"] and common["original"] > .0109
        assert run["half"]["separation"] < 0
        assert run["separate"]["separation"] > .00027
