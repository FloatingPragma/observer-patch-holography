"""Check the two delayed forecasts, sharp prices and missed-turn bound."""

import numpy as np
import pytest

from ..joint_price import bath
from . import extra_turns, port_work, release


@pytest.fixture(scope="module")
def prepared():
    return port_work.setup()


def test_extrapolation_on_the_whole_frequency_interval():
    theta = np.linspace(0, np.arccos(1/3), 1001)
    for n in (1, 2, 6, 12, 30):
        x = np.cos(np.outer(np.arange(1, n+1)+.5, theta))/np.cos(theta/2)
        raw, paid, bounds = port_work.forecast(x)
        residual = np.sin(theta/2)**(2*n)*bounds["invariant"]*3**n
        np.testing.assert_allclose(1-raw, residual, atol=1e-13)
        assert abs(1/np.sinc(theta/np.pi)-paid).max() < bounds["sharp"]+1e-13
    assert bounds["gain"] < 40
    with pytest.raises(ValueError):
        port_work.forecast([])


def test_four_price_comparisons(prepared):
    result = port_work.scan(prepared=prepared)
    assert result["bounds"]["sharp"] < 3e-12
    assert [r["home"] for r in result["results"]] == [1207, 1204, 1197, 1189]
    for row in result["results"]:
        assert row["remote_common"] < 1e-13 and row["remote_single"] > .30
        assert .86 < row["static"]["probability"] < .91
        assert row["moving"]["probability"] < 1e-12
        for key in ("invariant", "delayed"):
            assert row[key]["defect"] < 1e-12
        r = row["routes"]
        for key in ("sharp", "forecast"):
            assert .9986 < row[key]["probability"] < .9991
            assert abs(row[key]["probability"]-r["measured"]["memory"]) < 1e-12
        assert r["discrepancy"] < 1e-12
        assert np.min(np.subtract(r["alternate"], r["reference"])) > .19
    with pytest.raises(ValueError):
        port_work.readout(np.ones((3, 3))-np.eye(3)/2)


def test_finite_credits(prepared):
    r = extra_turns.scan(prepared)
    assert len(r["trials"]) == 12
    for row in r["trials"]:
        assert row["principal"] == 0
        assert row["principal_upper"] < 7e-13
        assert .03 < row["alternate_rate"] < .043
        assert abs(row["alternate"]/r["shots"]-row["alternate_rate"]) < .002
    lim = r["limits"]
    assert lim["contact"] < 2.785e-6 and lim["six_cycle"] < 5.57e-6
    assert abs((1-lim["refusal"])**r["shots"]*len(r["trials"])-.01) < 1e-11
    with pytest.raises(ValueError):
        extra_turns.zero_limit(attempts=0)


def test_hidden_oscillator_on_a_contact_and_on_the_exchange_cycle():
    # Keep one visible and one partly excited hidden mode. Use the original
    # state basis, without projecting out either oscillator or rotating the hops.
    dim = 9
    b = np.diag(np.sqrt(np.arange(1, dim)), 1)
    eye = np.eye(dim)
    orders = [(np.array([[0], [1]]), np.array([.12]), np.array([.03]), 1)]
    for sign in (-1, 1):
        orders.append((release.STATES, np.array([.09, -.12, .03]),
                       np.array([.03, .04, -.07]), sign))
    for words, visible, hidden, sign in orders:
        size = len(words)
        hop = np.zeros((size, size))
        costs = []
        for i in range(size):
            for j in range(i):
                step = words[i]-words[j]
                if abs(step).sum() == 1:
                    hop[i, j] = hop[j, i] = sign if i-j > 1 else 1
                    costs.append(bath.G*(1-np.exp(-.5*(step @ hidden)**2)))
        edges = np.abs(hop).sum(axis=1)
        diagonal = np.linspace(.11, .13, size)+bath.G*edges
        motion = np.diag(diagonal)-bath.G*hop
        base = np.kron(motion, np.eye(dim**2))
        lift = np.zeros_like(base)
        for i, placement in enumerate(words-.5):
            section = slice(i*dim**2, (i+1)*dim**2)
            v = b+(placement @ visible)*eye
            h = b+(placement @ hidden)*eye
            base[section, section] += .56*np.kron(v.T @ v, eye)
            lift[section, section] = np.kron(eye, h.T @ h)

        def lowest(turns):
            return np.linalg.eigvalsh(base+(.35+2*np.pi*turns)*lift)[0]

        start, one, many = map(lowest, (0, 1, 137))
        assert start < one < many < start+max(edges)*max(costs)
        assert abs(np.exp(-1j*(.35+2*np.pi*137))-np.exp(-.35j)) < 1e-12
