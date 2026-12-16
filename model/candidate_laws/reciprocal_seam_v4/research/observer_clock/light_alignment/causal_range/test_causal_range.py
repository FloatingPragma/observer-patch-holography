"""Check the directed message against a joint field, spin and position evolution."""

from itertools import permutations
from math import factorial

import numpy as np
import pytest
from scipy.linalg import expm

from ..... import dynamics
from ..joined import sector
from ..joint_price import bath
from . import echo, experiment, guide, signal


I = np.eye(2)
X = np.array([[0, 1], [1, 0]])
Y = np.array([[0, -1j], [1j, 0]])
Z = np.diag([1, -1])


def test_signed_launch_and_return():
    # Keep both initial populations fixed. Erase the sender phase on fresh copies.
    for a, b in permutations((17, 19)):
        pair = dynamics.Sector([(a, b)], {a: 4, b: 0}, [0])
        p = [abs(pair.evolve(1, np.array([s, 1])/np.sqrt(2))[1])**2 for s in (1j, -1j)]
        np.testing.assert_allclose(p, [0, 1], atol=1e-14)
        assert np.mean(p) == pytest.approx(.5)
        plain, mark = echo.traces([(a, b)], a, [b])
        assert (plain[1], mark[1]) == (0, 4)
        control = echo.traces([(a, b)], a, [b], (1, 0, 1))
        assert np.array_equal(*control)
    with pytest.raises(ValueError):
        echo.traces([(17, 19)], 17, [19], (1, 2, 1))


def test_unresolved_siblings():
    edges = [(681, 683), (681, 726), (726, 727), (726, 732)]
    for stride in (1, 2, 5):
        _, _, _, left, right = echo.traces(edges, 683, [681, 726, 727, 732], echo.MIRROR, stride)
        assert np.array_equal(left, right) == (stride != 5)


def contrast(maps):
    """Literal six-input readings and the sign-erased control."""
    signed = erased = identity = 0.
    for m in maps:
        t = np.trace(m)/2
        identity += abs(t)**2-np.linalg.norm(m-t*I)**2/6
        for axis in (X, Y, Z):
            for bit in (1, -1):
                effect = bit*m.conj().T @ axis @ m
                signed += np.trace(effect @ (I+bit*axis)).real/12
                erased += np.trace(effect).real/12
    assert signed == pytest.approx(identity, abs=1e-13)
    assert erased == pytest.approx(0., abs=1e-13)
    return signed


@pytest.mark.parametrize("rate", [bath.G, bath.G/2])
def test_direct_evolution(rate):
    # The independent dense generator has one oscillator and three different link axes.
    edges = np.array([[0, 1], [0, 2], [1, 2]])
    turns = np.array([1j*X, (I-1j*Y)/np.sqrt(2), Z])
    data = sector.Survey(edges, np.arange(3), turns, 0, .1)
    alpha = np.array([[.09], [-.07], [.12]])
    v, strength = signal.coupling(data, 3, alpha)
    matrix = signal.projected(data, 3, v)
    blocks = signal.columns(data, matrix)
    loss = signal.errors(rate, strength, data.smallest)
    bound = signal.visibility(data, blocks, rate, loss)
    size = 14
    down = np.diag(np.sqrt(np.arange(1, size)), 1)
    w = np.array([.22, .30, .27])
    h = np.kron(np.diag(np.repeat(w, 2)), np.eye(size)).astype(complex)
    h += np.kron(np.eye(6), .6*down.T @ down)
    for k, (a, b) in enumerate(edges):
        step = expm(alpha[k, 0]*(down.T-down))
        link = np.zeros((2*size, len(h)), complex)
        link[:, 2*a*size:2*(a+1)*size] = np.kron(turns[k], step)
        link[:, 2*b*size:2*(b+1)*size] = -np.eye(2*size)
        h += rate*link.conj().T @ link
    np.testing.assert_allclose(h[::size, ::size], rate*matrix.toarray()+np.diag(np.repeat(w, 2)),
                               atol=2e-14, rtol=0)
    coupling = h[:, ::size].copy()
    coupling[::size] = 0
    assert np.linalg.norm(coupling, 2)**2 <= loss["leakage"]
    full = expm(-1j*h)
    approx = sum((-1j*rate)**k/factorial(k)*part
                 for k, part in enumerate(blocks, 1))
    for k, (a, b) in enumerate(np.vstack((edges, edges[:, ::-1]))):
        frame = turns[k] if k < 3 else turns[k-3].conj().T
        maps = full[2*b*size:2*(b+1)*size, 2*a*size:2*(a+1)*size:size]
        maps = maps.reshape(2, size, 2).transpose(1, 0, 2)
        phase = np.exp(-1j*(3*rate+(w[a]+w[b])/2))
        assert np.linalg.norm(maps[0]-phase*approx[k], 2) <= loss["amplitude"]
        assert contrast(frame.conj().T @ maps) >= bound["score"]
    with pytest.raises(ValueError):
        signal.visibility(data, [np.zeros_like(blocks[0])], rate, loss)


def test_full_survey():
    report = experiment.experiment()
    assert (report["active"], report["parks"], report["modes"]) == (5111, (12, 18), 1677)
    assert report["cycles"] == 1677
    fast, slow = report["channels"]
    for channel in (fast, slow):
        assert channel["directions"] == 13574
        assert channel["trial_ceiling"] < channel["credit"]
        assert channel["moving_product"] < 3 and channel["product"] < 1
        assert channel["trace_duration"] > 2.41
    assert fast["score"] > .014 and fast["trials_per_direction"] <= 597000
    assert slow["score"] > .073 and slow["trials_per_direction"] <= 22000
    assert slow["moving_product"] < 1
    returns = report["echoes"]
    assert [r["trace"] for r in returns["controls"]] == [110, 345, 346, 348]
    for key in ("first", "second"):
        r = returns[key]
        assert (r["pulse"], r["electric"], r["common"], r["groups"]) == (1015, 357, 349, 200)
        assert r["silent"] == 261 and sum(r["first"].values()) == 461
        assert not r["tied"] and r["resolved"]["trace"] == r["common"]
        assert r["least_gap"] > .04
    assert returns["first"]["resolved"]["delay"] == 306
    assert returns["second"]["resolved"]["delay"] == 302
    assert returns["order"] == dict(same=233, lost=12, gained=8, reversed=61, both_tied=35)
    comparison = report["guide"]
    assert comparison["pairs"] == 19900
    for key, count, ratio in (("service", 19876, [337, 14]), ("unit", 18239, [68, 7])):
        metric = comparison[key]
        assert metric["ratio"] == ratio and metric["violations"] == count
        assert metric["witness"] == (3922, 1463) and len(metric["route"]) == 8
        assert metric["indices"] == (45, 113)


def test_straight_path_and_shortcut():
    import networkx as nx

    graph = nx.path_graph(5)
    assert guide.fit(graph, [0, 3, 4], [0, 6, 8], 2)["ratio"] == [1, 1]
    graph.add_edge(0, 4)
    result = guide.fit(graph, [0, 3, 4], [0, 6, 8], 2)
    assert result["ratio"] == [4, 1] and result["violations"] == 2
