"""Exhaustive detector checks on small systems and the two withheld comparisons."""

import networkx as nx
import numpy as np
import pytest
from scipy.linalg import expm

from ..joint_price import bath
from . import camera, comparison, experiment, receiver, ruler


def test_complex_internal_transport_and_all_thresholds():
    rng = np.random.default_rng(1284)
    links = np.array([(0, 1), (2, 1), (2, 0), (1, 3)])
    points = rng.normal(size=(4, 3))
    scores = points.repeat(3, axis=0)
    steps = []
    h = np.diag(np.tile([.05, .13, 1.7], 4)).astype(complex)
    for i, j in links:
        a = rng.normal(size=(3, 3))+1j*rng.normal(size=(3, 3))
        turn = expm(1j*(a+a.conj().T))
        steps.append(turn)
        x, y = np.eye(4)[[i, j]]
        move = np.kron(y[:, None], np.eye(3))-np.kron(x[:, None], turn.conj().T)
        h += bath.G*move @ move.conj().T
    values, states = np.linalg.eigh(h)
    u = expm(-1j*h)
    for psi in (states[:, 0], (states[:, 2]+1j*states[:, 5])/np.sqrt(2)):
        measured = receiver.evolve(h, scores, psi, points[1])
        direct = []
        for x in scores.T:
            ordered = np.unique(x)
            total = 0.
            for lo, hi in zip(ordered, ordered[1:]):
                def mean(sign):
                    arrival = u @ (np.where(x > lo, sign*1j, 1)*psi)
                    return x @ abs(arrival)**2

                total += (hi-lo)*(mean(1)-mean(-1))/2
            direct.append(total)
        np.testing.assert_allclose(measured["cuts"], direct, atol=1e-12, rtol=0)
        read = receiver.current(points, links, np.array(steps), psi, bath.G)
        assert abs(read["curvature"]-measured["curvature"]) < 1e-11
        image = camera.report(points, links, np.array(steps), psi)
        assert abs(image["curvature"]-measured["curvature"]) < 1e-11
        flipped = camera.report(points, links[:, ::-1],
                                np.array(steps).conj().transpose(0, 2, 1), psi)
        assert abs(flipped["curvature"]-image["curvature"]) < 1e-11
    # Compare against every line of the spectrum for a stationary input.
    weights = (abs(states.conj().T @ (scores*states[:, :1]))**2).sum(axis=1)
    ground = receiver.evolve(h, scores, states[:, 0], points[0])
    assert abs(ground["one_count"]-2*np.sin(values-values[0]) @ weights) < 1e-12


def test_reference_wave_and_independent_transfer_rate():
    # The uniform input on a ring can meet or miss the comparison.
    n = 30
    phi = 2*np.pi*np.arange(n)/n
    x = np.column_stack((np.sin(phi), np.cos(phi), np.zeros(n)))
    lap = nx.laplacian_matrix(nx.cycle_graph(n)).toarray()
    pulse = np.sum(x*(lap @ x))/n
    psi = np.ones(n)/np.sqrt(n)
    for g in (.25, .5, 1.):
        mass = 1.
        read = receiver.evolve(mass*np.eye(n)+g*lap, x, psi, np.zeros(3))
        assert abs(mass*read["curvature"]/pulse-2*g) < 1e-12
        assert abs(read["one_count"]-2*np.sin(g*pulse)) < 1e-12
        assert np.max(abs(np.array(read["erased"]))) < 1e-12


def test_signed_comparison_and_exact_local_square():
    # The largest violation of a signed scalar link occurs at opposite phases.
    left = comparison.certify([8*10**6, 6*10**6], {(0, 1): -10**6}, 4.)
    assert 4 < left <= 6-np.sqrt(2)
    columns = np.array([[200, 21, 100], [-310, 2, 31], [29, 1, -28]], dtype=np.int64)
    eta, tau = comparison.local(columns)
    d = columns/ruler.SCALE
    r = d.sum(axis=0)
    assert np.linalg.norm(d, 2)**2 < float(eta)
    expected = r @ np.linalg.solve(np.eye(3)-d.T @ d/float(eta), r)
    assert abs(float(tau)-expected) < 1e-16
    with pytest.raises(ValueError):
        receiver.allowances(.185, 2*bath.G, .123)


def test_registered_response_and_half_rate():
    run = experiment.experiment()
    assert run["active"] == 5111 and run["silent"] == 261
    assert 3.491 < run["pulse_trace"] < 3.492
    charge = run["electric"]
    assert 0 < charge["lost"] < .00058
    assert .0154 < charge["pulse_radial"] < .0155
    assert charge["charge_rms"] > 2.7*charge["pulse_rms"]
    assert charge["min_radius"] > 87 and len(charge["pairs"]) == 3
    assert np.min(np.linalg.eigvalsh(charge["pulse"])) > 1.13
    fast, slow = run["rates"]
    for entry in run["rates"]:
        assert set(entry["success"]) == {"volume", "ports", "observers"}
        assert entry["bounds"]["curvature_floor"] > 1
        assert entry["bounds"]["upper"] < entry["pulse_required"]
        assert entry["energy_required"] > entry["credit"]
        assert entry["errors"]["per_sign_axis"] < 5_900_000_000
        electric = entry["electric"]
        assert 0 < electric["fraction"] < .064
        assert 0 < electric["radial_high"] < electric["radial_rows"] < 1.65
        assert electric["radial_rows"]*entry["credit"] < .36
        assert electric["trace_low"] < entry["pulse_required"] < electric["trace_high"]
        decision = entry["camera"]
        assert decision["upper"] < .062 and decision["false_alarm"] < .003
        assert decision["threshold"] == 30 and decision["per_sign"] == 96
    assert fast["camera"]["required"] > .564 and fast["camera"]["missed"] < .003
    assert slow["camera"]["required"] > 1 and slow["camera"]["missed"] is None
    assert min(fast["success"].values()) > .0836
    assert min(slow["success"].values()) > .118
    assert fast["measured"][0] > .36 and fast["measured"][1] < 11.8
    assert slow["measured"][0] > .57 and slow["measured"][1] < 7.33
    assert {row["park"] for row in run["controls"]} == {12, 18}
    for control in run["controls"]:
        assert abs(control["curvature"]-7.60955) < .00001
        assert abs(control["one_count"]-7.38043) < .00001
        assert fast["measured"][0] < control["one_count"] < fast["measured"][1]
        assert control["signs"]["per_setting"] < 450000
        assert len(control["signs"]["scores"]) == 6
        assert np.max(abs(np.array(control["erased"]))) < 1e-10
        response = control["electric"]
        assert 1.415 < response["trace_ratio"] < 1.416
        assert .934 < response["relative_error"] < .935
        assert abs(response["radial"]-.101242) < .00001
        for key in ("trace_report", "radial_report"):
            observed = response[key]
            assert max(observed["forecast"]) < 1e-10
            assert 0 < observed["negative"] < observed["positive"] < 1
