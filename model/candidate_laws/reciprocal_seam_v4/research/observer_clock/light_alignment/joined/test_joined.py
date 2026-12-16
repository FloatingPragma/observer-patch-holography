"""Exhaustive memory signs on a small graph and independent field and receiver tests."""

from functools import reduce

import networkx as nx
import numpy as np
import pytest
from scipy.linalg import expm

from ..blank import spectrum
from ..interchange import fork
from ..joint_price import bath
from . import experiment, motion, probe, records, sector, threshold


def test_two_odd_cycles_in_a_full_memory_space():
    graph = nx.Graph([(0, 1), (0, 2), (1, 2), (1, 3), (2, 3)])
    address = {x: x for x in graph}
    identity = np.eye(16)
    links = {}
    for x, y in graph.edges:
        factors = [fork.I]*4
        for here, other in ((x, y), (y, x)):
            factors[here] = fork.AXES[sorted(graph[here]).index(other)]
        links[x, y] = links[y, x] = reduce(np.kron, factors)
    checks = []
    for path in nx.cycle_basis(graph, root=0):
        path.append(path[0])
        x, z, p, phase = sector.word(graph, address, path)
        dense = identity
        for i, j in zip(path, path[1:]):
            dense = links[i, j] @ dense
        factors = [np.linalg.matrix_power(fork.AXES[0], (x >> i) & 1)
                   @ np.linalg.matrix_power(fork.AXES[2], (z >> i) & 1) for i in range(4)]
        np.testing.assert_array_equal(dense, 1j**p*reduce(np.kron, factors))
        checks.append(dense/(1j**phase))

    def projection(result):
        p = identity
        for j, check in enumerate(checks):
            p = p @ (identity+(-1)**((result >> j) & 1)*check)/2
        return p

    chosen = projection(0)
    assert np.trace(chosen) == 4
    for result in range(4):
        correction = sector.prepare(graph, result)
        factors = [np.linalg.matrix_power(fork.AXES[0], (correction["apply_x"] >> i) & 1)
                   @ np.linalg.matrix_power(fork.AXES[2], (correction["apply_z"] >> i) & 1)
                   for i in range(4)]
        u = reduce(np.kron, factors)
        np.testing.assert_array_equal(u @ projection(result) @ u.conj().T, chosen)
    # Construct every transported frame. Verify even the non-tree steps.
    frame = {0: chosen}
    for x, y in nx.bfs_edges(graph, 0):
        frame[y] = links[x, y] @ frame[x]/(1j if x < y else -1j)
    for (x, y), op in links.items():
        np.testing.assert_array_equal(op @ frame[x], (1j if x < y else -1j)*frame[y])
    with pytest.raises(ValueError):
        sector.correction([1, 1], 0)


def test_one_mode_with_noncommuting_transports_and_reverse_links():
    size, omega = 18, .34
    edges = np.array([[0, 1], [2, 0], [1, 2], [2, 3]])
    alpha = np.array([[.18], [.12], [-.19], [.1]])
    ops = np.array([*fork.AXES, 1j*fork.I])
    block, penalty, tail = threshold.reduced(
        np.array([omega]), alpha, edges, ops, 4, np.array([0, 1, 2]))
    vac = np.arange(8)*size
    pos = np.delete(np.arange(8*size), vac)
    destroy = np.diag(np.sqrt(np.arange(1, size)), k=1)
    h = np.diag(np.tile(np.arange(size)*omega, 8)).astype(complex)
    for (i, j), u, (shift,) in zip(edges, ops, alpha, strict=True):
        write = np.kron(u, expm(shift*(destroy.T-destroy)))
        x, y = np.eye(4)[[i, j]]
        move = np.kron(y[:, None], np.eye(2*size))-np.kron(x[:, None], write.conj().T)
        h += bath.G*move @ move.conj().T
    np.testing.assert_allclose(h[np.ix_(vac, vac)], block.toarray(), atol=1e-13)
    off = h[np.ix_(vac, pos)]
    shifted = h[np.ix_(pos, pos)]-threshold.CUT*np.eye(len(pos))
    exact = off @ np.linalg.solve(shifted, off.conj().T)
    assert np.linalg.eigvalsh(penalty.toarray()-exact).min() >= -tail-1e-12
    # Compare against a separately inverted one-quantum block only.
    unweighted = np.zeros((8, 8), complex)
    for (x, y), u in zip(edges, ops, strict=True):
        if max(x, y) < 3:
            k = np.kron(np.eye(4)[:, y, None], fork.I)-np.kron(
                np.eye(4)[:, x, None], u.conj().T)
            unweighted += k @ k.conj().T
    src = h[np.ix_(vac+1, vac)]
    delta = omega-threshold.CUT
    direct = src.conj().T @ (src/delta-np.linalg.solve(
        delta*np.eye(8)+threshold.HOP*unweighted, src))
    recovered = threshold.recovery(
        np.array([omega]), alpha, np.exp(-alpha[:, 0]**2/2), edges, ops,
        4, [0, 1, 2], threshold.CUT, threshold.HOP)
    np.testing.assert_allclose(recovered.toarray(), direct, atol=1e-12, rtol=0)
    assert np.linalg.norm(direct) > .01
    graph = nx.Graph(edges.tolist())
    flight = motion.first_neighbour(graph, float(np.max(alpha**2)))
    step = expm(-1j*h)[np.ix_(vac, vac)]
    for site in graph:
        rows = [2*j+k for j in graph[site] for k in (0, 1)]
        hit = step[rows, threshold.pair(site)]
        assert np.linalg.eigvalsh(hit.conj().T @ hit).min() > flight["neighbour"]
    assert spectrum.factor_error(block) < 1e-6
    # Read a low joint eigenvector through electric quadratures on
    # separate copies. Evaluate all matching signs in the full matrix.
    values, states = np.linalg.eigh(h)
    psi = states[:, 0]
    theta = np.array([omega])
    weights = records.settings(theta)
    squares = []
    for k in range(len(weights)):
        quadrature = np.exp(-1j*omega*k)*destroy
        field = np.kron(np.eye(8), quadrature+quadrature.conj().T)
        squares.append(records.variance(theta)*np.linalg.norm(field @ psi)**2)
    charge = records.field_score(theta, weights, np.array(squares))
    rates = []
    for group in records.matchings(edges):
        negative = 0.
        for e in group:
            i, j = edges[e]
            op = np.kron(ops[e], expm(alpha[e, 0]*(destroy.T-destroy)))
            q = psi.reshape(4, -1)
            negative += np.linalg.norm(q[j]-op @ q[i])**2/2
        rates.append(negative)
    assert charge > 0 and records.hopping(rates) > 0
    assert abs(values[0]-charge-records.hopping(rates)) < 1e-11


def test_limits_are_enforced():
    with pytest.raises(ValueError):
        probe.allowance(100000, 10, 1)
    with pytest.raises(ValueError):
        threshold.partial_hop(.2, .01)
    with pytest.raises(ValueError):
        motion.first_neighbour(nx.star_graph(4), .05)
    with pytest.raises(ValueError):
        sector.prepare(nx.star_graph(4))


def test_simultaneous_purchase_motion_and_identity_readouts():
    result = experiment.experiment()
    modes = result["spectrum"]
    assert result["bridges"] == 261 and result["memory"]["cycles"] == 1677
    assert modes["tree"] == [288, 290, 291, 480, 481, 482, 483]
    assert set(modes["tree"]).isdisjoint(modes["remote"])
    assert modes["patch"] == 40
    assert .02814 < modes["lower"] < modes["estimate"] < modes["upper"] < .032104
    assert modes["raised_floor"] > .03684
    assert max(modes["error"], modes["raised_error"]) < threshold.MARGIN
    assert result["flight"]["neighbour"] > .0109
    budget = result["fixed_stops"]["budget"]
    assert budget["stops"] == 31 and budget["matchings"] == 5
    assert budget["risk"] < .005 and budget["accepted_copies"] < 1.63e14
    assert len(modes["signs"]) == 5
    for response, target in zip(result["fixed_stops"]["controls"],
                                [.061198779, .058525965], strict=True):
        assert abs(response["field"]-target) < 1e-9
        assert response["extra"] > .46
    for record in result["readings"]:
        switch = record["switch"]
        assert switch["flat_low"] > .143 and switch["low_refusal"]
        assert switch["high_floor"] > .323 and switch["far_floor"] > .323
        assert switch["near_refusal"] and switch["near_weight"] > .1136
        assert record["joint_flight"] > .00112
    for record in result["labels"]:
        turn, signed, echo, parallel, reversal = record["replay"]
        assert signed == pytest.approx(.75) and parallel == pytest.approx(.25)
        assert .36 < echo <= .5 and .24 < turn < .44 and reversal > .998
        assert record["reserve"]["error"] < .0019
        assert record["radius"] < .0145
        observed = np.asarray(record["counts"])/probe.SHOTS
        assert np.max(abs(observed-record["prediction"])) < record["radius"]
