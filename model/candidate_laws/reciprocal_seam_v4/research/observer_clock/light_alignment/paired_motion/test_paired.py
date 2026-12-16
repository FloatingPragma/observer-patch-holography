"""Tests of the paired charge independent of the sparse solves and the clock reader."""

from itertools import product
from types import SimpleNamespace

import numpy as np
import pytest
from scipy.linalg import expm
from scipy.sparse import csr_matrix

from ..interchange.reserve import switch
from . import charge, clock, contacts, echo, electric, experiment, reader


def test_reciprocal_resolution():
    panel = {(0, 3, 0): (-1, 1, 1), (0, 4, 1): (-1, 1, 1), (1, 4, 1): (1, -1, 1)}
    assert contacts.resolution(panel)[0, 0] == (3, 0)
    panel[2, 4, 1] = (1, 1, -1)
    with pytest.raises(ValueError):
        contacts.resolution(panel)
    with pytest.raises(ValueError):
        contacts.decode([0, 1], {}, 0, [0, 1])


def test_price_from_flows():
    # Two distinct grounds on an asymmetric cycle with a tail. Compare with
    # a minimum-norm solution in the edge variables on the ungrounded graph.
    b = np.array([[1, -1, 0, 0], [0, 1, -1, 0], [-1, 0, 1, 0], [0, 0, 1, -1]])
    lap = b.T @ b
    weights = np.array([3, 1])
    sources = np.eye(4)[:, [0, 2]]
    target = np.linalg.lstsq(b.T, sources-(sources @ weights[:, None])/4, rcond=None)[0]
    for home in (1, 3):
        live = np.delete(np.arange(4), home)
        table, pad = electric.green(csr_matrix(lap[np.ix_(live, live)]),
                                     np.searchsorted(live, [0, 2]), 3)
        expected = np.sum(target**2, axis=0)/12
        np.testing.assert_allclose(electric.price(table, weights), expected,
                                   atol=4*pad+1e-14, rtol=0)


def test_purchase_and_shifts():
    # Keep both signs, all refusal flags and the reverse switch explicitly.
    spectrum = np.array([.16, .21, .22])
    column = np.sqrt([.8, .15, .05])
    wave = np.kron(column, column)[:, None]
    price = np.add.outer(spectrum, spectrum).ravel()
    total = .33
    for a, b in ((0., 0.), (.01, -.01), (.01, .01)):
        u = switch(wave, [0.], price+a+b, total)
        np.testing.assert_allclose(u.T.conj() @ u, np.eye(len(u)), atol=1e-13)
        passed = float(np.sum(abs(u[:-1, 0])**2))
        assert passed == pytest.approx(0. if a+b else .64)


def test_turns_and_optical_command():
    for length in (1, 2, 5, 23):
        echo.round_trip(length)
    points = np.array([[0, -2, 1], [0, -1, 2], [0, -1, 0], [0, 0, 1]], dtype=float)
    data = SimpleNamespace(labels=np.arange(4), optics=points,
                           terminals=np.array([[0, 2], [0, 3], [1, 2], [1, 3]]))
    a, b = echo.phases(data, echo.JOINT)
    np.testing.assert_allclose(a*b, np.exp(1j*charge.PITCH*(points @ echo.JOINT)))
    assert a[0] == a[1] and b[0] != b[1]
    assert np.all(echo.phases(data, charge.DIRECTION)[1] == 1)


def test_dense_clock_and_meter():
    coordinates = np.array(list(product([0., 1.], repeat=3)))
    edges = np.array([(i, j) for i in range(8) for j in range(i)
                      if sum(abs(coordinates[i]-coordinates[j])) == 1])
    rate = np.linspace(.075, .14, len(edges))
    price = np.linspace(.16, .28, 8)
    data = SimpleNamespace(reports=np.arange(8), edges=edges)
    lap = charge.kinetic(data, rate)
    h = lap.toarray()+np.diag(price)
    values, modes = np.linalg.eigh(h)
    v = modes[:, 0]
    j = reader.ports(edges, rate, price)
    np.testing.assert_allclose((j.T @ j).toarray(), h, atol=1e-14)
    np.testing.assert_allclose(reader.taps(j, v), np.sin(np.array([2, 4])*np.sqrt(values[0]))**2)
    k = charge.curvature(data, rate, v, coordinates)
    x = coordinates @ echo.JOINT
    phase = np.exp(1j*charge.PITCH*x)
    rows = clock.response(csr_matrix(h), v, coordinates, values[0], k, k, phase,
                          charge.PITCH, echo.JOINT)
    # Differentiate a dense position experiment by a central finite difference.
    eps = 1e-5
    for t, row in zip(clock.STOPS, rows[1:], strict=True):
        f = expm(-1j*t*h)
        plus, minus = [abs(f @ (v[:, None]*np.exp(s*1j*eps*coordinates)))**2 for s in (1, -1)]
        step = coordinates.T @ (plus-minus)/(2*t*eps)
        np.testing.assert_allclose(step, row["tensor"], atol=1e-9, rtol=0)
        assert np.linalg.eigvalsh(k-step).min() > -1e-9


def test_level_202():
    out = experiment.experiment()
    assert out["reports"] == 11778 and out["calibration"] == .25
    g = out["graph"]
    assert g["one"]["components"] == 855 and g["one"]["ranks"][-1] == 0
    assert g["two"]["largest"] == 11754 and g["all"]["components"] == 1
    assert g["all"]["ranks"] == [0, 33, 518, 11227]
    assert out["signals"]["signed"] == 16581 and out["signals"]["additional"] == 5084
    relay = out["comparisons"]["relay"]
    assert relay["complete"] == 933 and relay["deep"] == 0
    np.testing.assert_allclose(relay["full"], np.eye(3)*3*np.pi/32, atol=1e-12)
    assert out["paths"]["longest"] == 128 and out["paths"]["single"] == [589, 588]
    assert out["electric"]["error"] < 1.6e-8
    for key, group in out["results"]["relay"].items():
        adjusted = key in ("terminal", "occurrence")
        for arm in group.values():
            assert arm["price"] == pytest.approx(arm["moving"]+arm["static"])
            assert arm["residual"] < 1e-10
            assert arm["purchase"]["success"] > .99997
            assert arm["error"] > .02
            assert (arm["local"]["error"] < .01) == adjusted
            assert arm["mixed"]["signed_motion"] > 0
        assert out["results"]["equal"][key]["shared"]["local"]["error"] > .01
    main = out["results"]["relay"]["terminal"]["shared"]
    np.testing.assert_allclose(main["tensor"], out["repeat"]["tensor"], atol=1e-10, rtol=0)
    for home, arm in zip(out["homes"], [main, out["repeat"]], strict=True):
        assert .1641706 < arm["floor"] < arm["price"] < .1641708
        assert arm["echo"]["lower"] < arm["echo"]["work"] < arm["echo"]["upper"]
        assert arm["echo"]["work"] > 2*arm["omit"]["work"]
        assert arm["echo"]["along"][1] > 0 > arm["omit"]["along"][1]
        assert arm["reading"]["home"] == home
        bank = arm["reading"]["sample"]
        lo, hi = bank["forecast"]["mean"]
        assert bank["compatible"] and lo < arm["price"] < hi and hi-lo < .00052
        at8 = arm["clock"][-1]
        assert .074 < at8["relative"]["error"] < .075 and at8["stationarity_error"] < 1e-8
    errors = [x["error"] for x in out["common"]]
    assert errors[0] < .007 < .01 < errors[1] < .012 < .028 < errors[2] < .029
    assert .20 < errors[-1] < .21
    for key, group in out["results"]["relay"].items():
        one, two, last = group["shared"]["clock"][1:]
        assert one["coherent"]["plain"] < .00029
        assert two["coherent"]["predicted"] < .00032
        assert last["coherent"]["plain"] > .0112
        assert last["coherent"]["predicted"] < .0084
        if key in ("terminal", "occurrence"):
            assert two["neutral"]["frozen_error"] < .0075
            assert .031 < last["neutral"]["frozen_error"] < .035
            assert .019 < last["neutral"]["error"] < .022
            assert last["coherent"]["predicted"] < .0041


def test_running_reference():
    # Full dense neutral amplitude rows and a time-dependent charge derivative
    # on an asymmetric guide. Adding a common voltage changes no trajectory.
    x = np.array([[0., 0, 0], [1., 0, 0], [0, 1., 0], [0, 0, 1.], [1., 1., 0]])
    a = np.array([[0, 1], [1, 2], [2, 0], [0, 3], [3, 4], [4, 1]])
    gauge = SimpleNamespace(edges=a, reports=np.arange(len(x)))
    rate = np.array([.04, .061, .044, .053, .067, .055])
    lap = charge.kinetic(gauge, rate)
    v = np.ones(len(x))/np.sqrt(len(x))
    k = charge.curvature(gauge, rate, v, x)
    w = np.full(len(v), .192)
    h = csr_matrix(lap.toarray()+np.diag(w))
    phase = np.exp(1j*charge.PITCH*(x @ echo.JOINT))
    table = clock.response(h, v, x, w[0], k, k, phase, charge.PITCH, echo.JOINT)
    signals = []
    for t in clock.STOPS:
        u = expm(-1j*t*lap.toarray())
        delta = x[:, None, :]-x[None, :, :]
        expected = np.einsum("ij,ijk,ijl->ikl", u.imag/t, delta, delta)
        signals.append(clock.propagate(lap, x, t))
        np.testing.assert_allclose(signals[-1], expected, atol=1e-12)
    clock.moving_reference(table, signals, v, k, k)
    clock.coherent(table, lap, w, v**2, x)
    for row in table[1:]:
        assert row["neutral"]["error"] < 1e-10
        assert row["coherent"]["plain"] < 1e-10
        assert row["coherent"]["predicted"] < 1e-10
