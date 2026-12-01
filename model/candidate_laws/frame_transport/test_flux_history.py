import networkx as nx
import numpy as np
import pytest
from scipy.linalg import expm

from model.executable_model import carrier
from . import flux_completion, flux_history, law


def test_recover_nonzero_divergence_and_simultaneous_signed_circulations():
    board = carrier.federation(0)
    flow = {tuple(sorted((p // 12, q // 12))): 0 for p, q in board.external}
    graph = nx.Graph()
    graph.add_edges_from(flow)
    tree = nx.bfs_tree(graph, 0, sort_neighbors=sorted).to_undirected()

    def send(route, amount):
        for u, v in zip(route, route[1:]):
            flow[min(u, v), max(u, v)] += amount if u < v else -amount

    # An open current supplies the nonzero divergence. Twelve times around
    # a circuit, for example, has zero divergence but a visible face phase.
    send(nx.shortest_path(tree, 2, 15), 2)
    chords = [edge for edge in flow if not tree.has_edge(*edge)]
    for (u, v), amount in zip(chords, [-121, -35, -1, 0, 1, 7, 12, 59, 61, 237, 2], strict=True):
        send([u, *nx.shortest_path(tree, v, u)], amount)
    divergence = [0] * len(graph)
    for (u, v), amount in flow.items():
        divergence[u] += amount
        divergence[v] -= amount
    assert {u: n for u, n in enumerate(divergence) if n} == {2: 2, 15: -2}
    for root in (0, 6, 19):
        recovered = flux_history.recover_edges(tree, root, divergence, {e: flow[e] for e in chords})
        assert recovered == {e: n % 60 for e, n in flow.items()}


def _circuit_fixture():
    board = carrier.federation(0)
    _, receipt = flux_history._graph_audit(0)
    path = receipt['port_walk']
    assert path[0] == path[-1] and receipt['hole'] not in path
    native_edges = {tuple(sorted(edge)) for edge in board.seams}
    assert all(tuple(sorted(edge)) in native_edges for edge in zip(path, path[1:]))
    loads = np.ones(12, dtype=int)
    loads[path[0] % 12], loads[receipt['hole'] % 12] = 2, 0
    exports = np.zeros(12, dtype=int)
    for p, q in zip(path, path[1:]):
        if p // 12 != q // 12:
            if p // 12 == path[0] // 12:
                exports[p % 12] += 1
            if q // 12 == path[0] // 12:
                exports[q % 12] -= 1
    assert sum(exports) == 0 and sum(exports[receipt['face']]) == 1
    return loads, exports, tuple(receipt['face'])


def test_individual_charge_aliases_and_complete_two_setting_readout():
    loads, exports, face = _circuit_fixture()
    for species, period in ((law.A, 30), (law.B, 20)):
        tables = []
        for w in range(60):
            cost = flux_completion.completed_cost(species, loads, w * exports)
            actual = flux_history._read_face(cost, face)
            # The oriented incidence and the odd-charge sign determine the
            # two reference-arm probabilities independently of the link chart.
            units = sum(loads[list(face)]) + w + 30
            angle = 2 * np.pi * species.load * units / 60
            expected = (1 + np.array([np.cos(angle), -np.cos(angle), np.sin(angle), -np.sin(angle)])) / 2
            np.testing.assert_allclose(actual, expected, rtol=0, atol=1e-12)
            tables.append(actual)
        # Compare *every* pair including aliases, using both quadratures.
        for u in range(60):
            for v in range(u):
                assert np.allclose(tables[u], tables[v], rtol=0, atol=1e-12) == ((u - v) % period == 0)


def test_fundamental_circuits_reject_nonseam_shortcuts_on_the_larger_board(monkeypatch):
    route = flux_history._route_in_cell

    def shortcut(a, b, hole):
        if min(a, b) >= 240 and a != b:
            return [a, b]
        return route(a, b, hole)

    monkeypatch.setattr(flux_history, '_route_in_cell', shortcut)
    with pytest.raises(ArithmeticError, match='no carrier seam'):
        flux_history._graph_audit(1)


def test_face_instrument_from_three_full_seam_pulses_and_a_stationary_reference():
    loads, exports, face = _circuit_fixture()
    for species in law.FRAMED:
        base = law.seam_at(0, species.rule, species.kappa)
        cost = flux_completion.completed_cost(species, loads, 7 * exports)
        path_amplitude = 1
        for u, v in zip(face, face[1:] + face[:1]):
            generator = flux_completion.completed_seam(species, u, v, loads, 7 * exports, 'generator')
            outgoing = expm(-1j * np.pi * generator) @ base.J[:, base.loads.index((1, 0))]
            blank_target = base.J[:, base.loads.index((0, 1))]
            amplitude = np.vdot(blank_target, outgoing)
            np.testing.assert_allclose(outgoing, amplitude * blank_target, atol=1e-13, rtol=0)
            path_amplitude *= amplitude
        mixer = np.array([[1, 1], [1, -1]]) / np.sqrt(2)
        readings = [abs(mixer @ np.array([1, ref * path_amplitude]) / np.sqrt(2)) ** 2 for ref in (1, -1j)]
        np.testing.assert_allclose(np.concatenate(readings), flux_history._read_face(cost, face), atol=1e-12, rtol=0)


def test_native_registered_pulse_transfers_and_wraps_the_history_register_in_both_directions():
    seam = law.seam(law.REGISTERED, *carrier.federation(0).external[0])
    pulse = expm(-1j * np.pi * seam.h)
    left = np.tile([p for p, _ in seam.loads], 1 + len(seam.labels))
    last = flux_completion.link_period() - 1
    one_two = seam.J[:, seam.loads.index((1, 2))]
    two_one = seam.J[:, seam.loads.index((2, 1))]
    # Give the two instructions different complex amplitudes to expose either
    # sign error or loss of their relative phase, and retain every output.
    source = {last: two_one / np.sqrt(2), 0: 1j * one_two / np.sqrt(2)}
    result = flux_completion.lifted_seam_action(pulse, source, left)
    expected = {0: one_two / np.sqrt(2), last: 1j * two_one / np.sqrt(2)}
    for residue in set(expected) | set(result):
        np.testing.assert_allclose(result.get(residue, 0), expected.get(residue, 0), atol=1e-12, rtol=0)


def test_recovery_rejects_malformed_balances_trees_and_chords():
    tree = nx.path_graph(3)
    for divergence in ([0, 0], [0, 0, 0, 0], [0.25, 0, -0.25], [False, 0, 0], [0, 1, 0]):
        with pytest.raises(ValueError):
            flux_history.recover_edges(tree, 0, divergence, {})
    for chord in ({(0, 0): 1}, {(0, 1): 3}, {(2, 0): 3}, {(0, 3): 1}, {(0, 2): 0.5}):
        with pytest.raises(ValueError):
            flux_history.recover_edges(tree, 0, [0] * 3, chord)
    for graph in (nx.empty_graph(3), nx.cycle_graph(3), nx.DiGraph(tree), nx.MultiGraph(tree)):
        with pytest.raises(ValueError):
            flux_history.recover_edges(graph, 0, [0] * 3, {})
