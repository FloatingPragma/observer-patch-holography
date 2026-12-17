"""Check the charge debits, positive witness, alternate law and two fresh sources."""

from fractions import Fraction

import networkx as nx
import numpy as np
import pytest
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh, splu

from ..joint_price import bath
from . import bounds, contact, purchases


@pytest.fixture(scope="module")
def data():
    return purchases.acquire()


def test_independent_potential_at_every_held_address(data):
    # Solve voltage differences with the opposite removed as the voltage origin.
    # This uses neither the charged paths nor a curl fit.
    graph = data.graph.copy()
    graph.add_edges_from([(12, 1), (18, 1057)])
    nodes = sorted(graph)
    lap = nx.laplacian_matrix(graph, nodelist=nodes).tocsc()
    for park, readings in data.held.items():
        keep = np.array([i for i, x in enumerate(nodes) if x != park])
        sub = lap[keep][:, keep].astype(float)
        solve = splu(sub).solve
        for start in range(0, len(keep), 96):
            ids = np.arange(start, min(start+96, len(keep)))
            unit = np.zeros((len(keep), len(ids)))
            unit[ids, np.arange(len(ids))] = 1
            psi = solve(unit)
            for x, val in zip(keep[ids], psi[ids, np.arange(len(ids))], strict=True):
                if nodes[x] in readings:
                    a, b = readings[nodes[x]]
                    assert a*purchases.supplier.BIN < val/12 < b*purchases.supplier.BIN
        assert set(readings) == set(data.graph)


def test_controlled_debits_across_thresholds():
    s = purchases.SCALE**2
    for z in (-9*s, -s+1, 0, 3*s, 9*s-1):
        a, b = purchases.debit((z-2, z+2))
        for value in (z-2, z, z+2):
            assert a*s <= value*purchases.FINE <= b*s
    with pytest.raises(ValueError):
        purchases.debit((-20*s, 3*s))


def test_field_price_and_disconnected_obstruction(data):
    panel = bounds.compare(data)
    assert panel["active"] == 5111 and panel["links"] == 6787
    assert panel["bridges"] == panel["bare_sites"] == 261
    assert .0026 < panel["lower"] < panel["upper"] < .050732
    assert panel["failure_ceiling"] < 4e-12
    for row in panel["parks"]:
        assert row["width"] < 4.1e-8
        assert row["raw_floor"] > .1136
        credit = row["credit"]
        assert credit["high_success"] > .326
        assert credit["scalar_low_success"] > .00084
        assert max(credit["high_miss"], credit["scalar_low_miss"]) < 1e-12
    # Compare against a separately diagonalized scalar comparison operator.
    nodes = sorted(data.graph)
    index = {x: i for i, x in enumerate(nodes)}
    potential = np.zeros(len(nodes))
    for (x, y), (_, price) in data.link.items():
        potential[[index[x], index[y]]] += bounds.edge(price)/bounds.TICKS
    lap = nx.laplacian_matrix(data.graph, nodelist=nodes)
    scalar = lap*.25+diags(potential)
    actual = eigsh(scalar, k=1, sigma=0., which="LM", v0=np.ones(len(nodes)),
                   return_eigenvectors=False)[0]
    assert panel["lower"] <= actual < panel["lower"]+1e-7
    # In the control the carried state is scalar and every write is projected
    # onto its gradient. The uniform vacuum is then an exact zero after balance.
    np.testing.assert_array_equal(lap @ np.ones(len(nodes)), 0.)
    trial = np.array([panel["trial"].get(x, 0)/1e8 for x in nodes])
    assert .05 < bath.G*(trial @ (lap @ trial))/(trial @ trial) < panel["upper"]
    assert abs(trial.sum()/np.linalg.norm(trial))**2/len(nodes) > .001
    cut = data.graph.subgraph(panel["trial"])
    assert nx.is_tree(cut)
    assert np.linalg.eigvalsh(nx.laplacian_matrix(cut).toarray())[0] < 1e-12


def test_price_minorant_on_explicit_oscillators():
    # Keep one normalized mode and two distinct vacua. The second displacement
    # has squared magnitude t/(12 sin theta). Allocate t theta of the field.
    dim = 24
    destroy = np.diag(np.sqrt(np.arange(1, dim)), 1)
    eye = np.eye(dim)
    for t in (Fraction(1, 40), Fraction(2, 5), Fraction(4, 5)):
        price = (1-t)/(12*bounds.QUANTUM)
        for theta in (.05, .31, 1.22):
            k = float(t)*theta
            delta = np.sqrt(float(t)/(12*np.sin(theta)))
            change = destroy+delta*eye
            h = np.block([[.5*eye+k*destroy.T @ destroy, -.5*eye],
                          [-.5*eye, .5*eye+k*change.T @ change]])
            overlap = np.exp(-.5*delta**2)
            limit = .5+.5*k-np.sqrt(.25+.25*k*k+.5*k*overlap)
            assert 0 < bounds.edge(price)/bounds.TICKS <= limit < np.linalg.eigvalsh(h)[0]
    assert bounds.edge(9*purchases.FINE) == 0


def test_reference_and_contacts_with_each_new_park(data):
    banks = contact.compare(data)["banks"]
    for row in banks:
        costs = []
        for run in row["tests"]:
            assert run["chart_radius"] < 3e-12
            for pred, output in (("raw", "first"), ("balanced", "second")):
                low, high = run[pred]
                a, b = run[output]["debit"]
                c, d = run[output]["clock"]
                assert run[output]["weight"] > .98
                assert low <= min(a, c) <= max(b, d) <= high
                assert max(a, c) <= min(b, d)
            assert max(row["flat"][0], run["second"]["debit"][0]) <= min(
                row["flat"][1], run["second"]["debit"][1])
            costs.append(run["raw"])
        assert costs[0][1] < costs[1][0]
    assert banks[0]["flat"][0] > banks[1]["flat"][1]
    with pytest.raises(ValueError):
        contact.predict(np.array([0., .1]), np.ones(2), np.array([-.1, .2]))
