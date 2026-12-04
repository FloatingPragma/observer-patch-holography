"""Reproduce the two-component matching product on explicit twelve-port cells."""

import networkx as nx
import numpy as np
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.openwave.receipts import matches
from model.candidate_laws.reciprocal_seam.openwave.row_12.submission_preparation import headline
from model.candidate_laws.reciprocal_seam.openwave.row_29.wave_clock import tangent
from model.candidate_laws.reciprocal_seam.openwave.row_30 import routed_matter as study
from model.candidate_laws.reciprocal_seam.openwave.row_30.matter_band import CARRIER, bloch_columns


def test_full_physical_port_word_reproduces_logical_phase_cycle():
    size, j, l, delta = 9, 4, 2, 0.7
    owner, _, edges = tangent(size)
    cells = 2 * size**2
    setup = headline.read_receipt(headline.HERE / "data", "calibration-and-chart.json")["chart"]
    local = nx.Graph()
    local.add_edges_from(setup["internal_edges"])
    mouths = setup["cells"][0]["mouths"]
    basis = bloch_columns(size, j, l)
    physical = np.zeros((cells, 12, 2), dtype=complex)
    physical[:, 0] = basis
    visited = set()
    for direction, exposure in ((0, delta/2), (1, delta/2), (2, delta), (1, delta/2), (0, delta/2)):
        mouth = mouths[direction]
        path = nx.shortest_path(local, 0, mouth)
        # A pi bond is the stock permutation. Keep all other 11 addresses in each cell.
        for a, b in zip(path, path[1:]):
            physical[:, [a, b]] = physical[:, [b, a]]
        gate = expm(-1j * exposure * np.array([[8.5, -0.5], [-0.5, 8.5]]))
        dm, dn = ((0, 0), (-1, 0), (0, -1))[direction]
        for m in range(size):
            for n in range(size):
                a, b = owner(m, n, 0), owner(m+dm, n+dn, 1)
                visited.add(tuple(sorted((a, b))))
                physical[[a, b], mouth] = gate @ physical[[a, b], mouth]
        for a, b in reversed(list(zip(path, path[1:]))):
            physical[:, [a, b]] = physical[:, [b, a]]
    expected = study.routed_period(2*np.pi*j/size, 2*np.pi*l/size, delta)
    assert visited == set(edges)
    np.testing.assert_allclose(physical[:, 0], np.exp(-1j*CARRIER*delta) * basis @ expected, atol=1e-14)
    assert np.count_nonzero(physical[:, 1:]) == 0


def test_routed_columns_and_uniform_error_receipt():
    record = study.report()
    assert matches(study.OUT, record)
    assert len(record["physical_routes"]["gateways"]) == 9
    panels = record["periodic_matching_schedule"]["comparisons"]
    assert all(0 < panel["operator_error_over_all_modes"] <= panel["rigorous_upper_bound"] for panel in panels)
    assert panels[-1]["rigorous_upper_bound"] < 0.0044
