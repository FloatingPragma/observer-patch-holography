from fractions import Fraction
from hashlib import sha256
import json

import networkx as nx
import numpy as np
from sympy import GF, Matrix

from model.candidate_laws.reciprocal_seam.electric import ElectricField
from model.candidate_laws.reciprocal_seam.openwave.row_04.phase_domain import APERTURE_SHA256
from model.candidate_laws.reciprocal_seam.openwave.row_04.test_phase_domain import camera_hexagons
from model.candidate_laws.reciprocal_seam.openwave.row_20.camera_electrostatics import (
    CAMERA, HERE, boundary_matrix, panel, plane_cycles, projected_norms, route_current,
)


def test_exact_projection_with_a_hole_a_bridge_and_an_isolated_observer():
    edges = [(0, 1), (0, 2), (1, 2), (1, 3), (2, 3), (3, 4)]
    index = {edge: i for i, edge in enumerate(edges)}
    graph = nx.Graph()
    graph.add_edges_from(edges)
    graph.add_node(5)
    active = boundary_matrix(index, [[0, 1, 2]])
    cycles = boundary_matrix(index, plane_cycles(graph))
    expected_dimension = len(edges) - len(graph) + nx.number_connected_components(graph)
    assert cycles.shape[1] == expected_dimension == 2
    j = np.eye(len(edges), dtype=int)[:, [0, 5]]
    hole = boundary_matrix(index, [[1, 2, 3]])
    currents = np.column_stack((j, active, hole))
    total = projected_norms(cycles, currents)
    face = projected_norms(active, currents)
    assert total == [Fraction(3, 8), 0, 3, 3]
    assert face == [Fraction(1, 3), 0, 3, Fraction(1, 3)]

    # A launch on 0--1 has a mean with a signed circulation on the second triangle.
    # Compensate its active-face component to prepare that stationary word directly.
    stationary = [Fraction(int(x)) - Fraction(int(y), 3) for x, y in zip(j[:, 0], active[:, 0])]
    field = ElectricField(edges, dict(zip(edges, stationary)), faces=[(0, 1, 2)])
    for _ in range(10):
        assert [field.read(*edge) for edge in edges] == stationary
        assert field.read(1, 2) + field.read(2, 3) + field.read(3, 1) == Fraction(-1, 3)
        field.step()


def test_booked_launch_orientation_on_either_birth_endpoint_and_either_stock_order():
    index = {(2, 3): 0, (1, 2): 1, (1, 3): 2}
    for first, second, observed in ((24, 18, -3), (18, 24, 3)):
        birth = (2, 3, 1, first, second, observed)
        assert route_current(index, birth).tolist() == [1, 0, 0]
        assert route_current(index, birth, 2, 1).tolist() == [1, 1, 0]
        assert route_current(index, birth, 3, 1).tolist() == [1, 0, -1]


def test_vacant_receiver_can_consume_the_rank_49_double_before_the_named_birth():
    measured = panel(json.loads(CAMERA.read_bytes()), 8)
    assert measured["receiver_vacant_before_primary"] == {"named_birth": 4, "earlier_repair": 1}
    a, b = 1557806150, 1557806151
    launches = {tuple(r["path"]): r for r in measured["launches"] if r["birth"] == [a, b]}
    earlier = launches[a, b, 1557806149]["earlier_repair_if_receiver_already_vacant"]
    assert earlier == [1557806149, b, 45]
    assert launches[a, b, 1557806148]["earlier_repair_if_receiver_already_vacant"] is None


def path_columns(edges, paths):
    """Oriented path currents, with the final return edge explicit on closed paths."""
    index = {e: i for i, e in enumerate(edges)}
    currents = np.zeros((len(edges), len(paths)), dtype=np.int64)
    for column, path in enumerate(paths):
        for a, b in zip(path, path[1:]):
            currents[index[min(a, b), max(a, b)], column] += 1 if a < b else -1
    return currents


def test_every_stationary_period_and_early_vacancy_on_the_archived_camera():
    raw = CAMERA.read_bytes()
    camera = json.loads(raw)
    receipt = json.loads((HERE / "camera-electrostatics.json").read_bytes())
    assert sha256(raw).hexdigest() == receipt["camera_sha256"] == APERTURE_SHA256
    assert [p["radius"] for p in receipt["panels"]] == [8, 24]
    prime = 10007
    for measured in receipt["panels"]:
        sites = {a for a, ring in camera["sites"] if ring <= measured["radius"]}
        gates = {(a, b): (rank, first) for a, b, rank, first, *_ in camera["gateways"]
                 if rank is not None and a in sites and b in sites}
        edges = list(gates)
        graph = nx.Graph()
        graph.add_nodes_from(sites)
        graph.add_edges_from(edges)
        paths = {}
        for (a, b), (rank, first) in gates.items():
            if first >> 4 != 1:
                continue
            paths[a, b] = None
            double = a if first & 3 == 2 else b
            for donor, partner in ((a, b), (b, a)):
                for receiver in set(graph[donor]) - {partner}:
                    path = (receiver, a, b) if donor == a else (a, b, receiver)
                    contact = tuple(sorted((double, receiver)))
                    earlier = contact in gates and gates[contact][0] < rank
                    paths[path] = [*contact, gates[contact][0]] if earlier else None
        rows = {tuple(row["path"]): row for row in measured["launches"]}
        assert len(rows) == len(measured["launches"]) and rows.keys() == paths.keys()

        # A nonzero cycle sum modulo this prime certifies a nonzero rational
        # sum. Invertibility of the Gram matrix modulo p makes reduction valid.
        faces = camera_hexagons(edges)
        active = path_columns(edges, [(*f, f[0]) for f in faces])
        gram = Matrix((active.T @ active).tolist()).to_DM().convert_to(GF(prime))
        inverse = np.asarray(gram.inv().to_Matrix(), dtype=np.int64)
        launch = path_columns(edges, paths)
        stationary = (launch - active @ (inverse @ (active.T @ launch) % prime)) % prime
        cycles = path_columns(edges, [(*c, c[0]) for c in nx.cycle_basis(graph)])
        has_period = np.any(cycles.T @ stationary % prime != 0, axis=0)
        bridges = {tuple(sorted(e)) for e in nx.bridges(graph)}
        for path, nonzero in zip(paths, has_period, strict=True):
            assert rows[path]["stationary"] == ("nonzero_loop_sum" if nonzero else "gradient_voltage")
            if not nonzero:
                # On these cameras the entire remaining path consists of
                # bridges, proving its exact zero circulation in characteristic zero.
                assert all(tuple(sorted(e)) in bridges for e in zip(path, path[1:]))
            if len(path) == 3:
                assert rows[path]["earlier_repair_if_receiver_already_vacant"] == paths[path]
