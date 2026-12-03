from fractions import Fraction

import networkx as nx
import numpy as np

from model.candidate_laws.reciprocal_seam.electric import ElectricField
from model.candidate_laws.reciprocal_seam.openwave.row_20.camera_electrostatics import (
    boundary_matrix, plane_cycles, projected_norms, route_current,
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
