"""Independent record-level tests for the comparison instrument and its Poisson response."""
import json
import math
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.sparse.csgraph import shortest_path

from model.candidate_laws.mamenas_visser import candidate as law
from model.executable_model import cell, federation
from model.candidate_laws.mamenas_visser.openwave.row_20.comparison_green.instrument import (
    PROJ, SWAP, geometry, lean_labels, occupation, one_contact, schedule,
)
from model.candidate_laws.mamenas_visser.openwave.row_20.comparison_green.__main__ import AGES, CAL, N


def test_shared_signs_distinguish_return_and_the_specified_delivered_channels():
    rng = np.random.default_rng(8100)
    psi = rng.normal(size=36) + 1j*rng.normal(size=36)
    psi /= np.linalg.norm(psi)
    rho = np.outer(psi, psi.conj())
    dephased = law.channel(PROJ, rho)
    np.testing.assert_allclose(dephased, (rho + SWAP @ rho @ SWAP)/2, atol=1e-14)
    a, b = law.marginals(rho)
    for side in law.marginals(dephased):
        np.testing.assert_allclose(side, (a+b)/2, atol=1e-14)
    for eta in ((0, 1), (1, 0)):
        u = one_contact(eta, 0, 1, "retained")
        d = one_contact(eta, 0, 1, "delivered")
        k = one_contact(eta, 0, 1, "ordered_reset")
        for v in (d, k):
            np.testing.assert_allclose(v.sum(axis=1), u.sum(axis=1), atol=1e-14)
        np.testing.assert_allclose(d.sum(axis=0), [0, 1, 0, 0], atol=1e-14)
        np.testing.assert_allclose(u.sum(axis=0), [0, 0.5, 0.5, 0], atol=1e-14)
        assert max(k.sum(axis=0)) > .99999


def test_every_cell_green_entry_and_flux_exact_after_explicit_port_relabel():
    board = cell()
    perm = lean_labels(board)
    assert len(set(perm)) == 12
    d = shortest_path(board.adjacency(), unweighted=True).astype(int)
    vals = [Fraction(7, 36), Fraction(1, 90), Fraction(-7, 180), Fraction(-1, 18)]
    g = np.array([[vals[k] for k in row] for row in d])
    lap = board.laplacian().toarray().astype(int)
    assert all(x == 0 for x in g.sum(axis=0))
    for a, b in np.ndindex(12, 12):
        assert (lap @ g)[a, b] == Fraction(int(a == b)) - Fraction(1, 12)
        if d[a, b]:
            assert g[a, b] == Fraction(1, 10*int(d[a, b])) - Fraction(4, 45)


def test_forward_acquisition_uses_actual_matching_contacts_on_every_board():
    for board in (cell(), federation(0), federation(1), federation(2)):
        menu = schedule(board)
        assert sorted(e for group in menu for e in group) == board.seams
        assert all(len(set(x for e in edges for x in e)) == 2*len(edges) for edges in menu)
    board = cell()
    menu = schedule(board)
    avg, end = occupation(board, [0], 3, menu)
    # Directly compose all three uniform edge offers and both branches of the local return.
    def visit(p):
        up = np.zeros_like(p)
        for ((a, b),) in menu:
            target = p.copy()
            target[a] = target[b] = (p[a]+p[b])/2
            up += target/len(menu)
        return up
    p0 = np.eye(12)[0]
    p1 = visit(p0)
    p2 = visit(p1)
    np.testing.assert_allclose(end[:, 0], visit(p2), atol=3e-15)
    np.testing.assert_allclose(avg[:, 0], (p0+p1+p2)/3, atol=3e-15)


def test_seeded_counts_distinguish_the_two_distance_rods_and_large_board_forecasts():
    receipt = json.loads(Path(__file__).with_name("results.json").read_text())
    for lab in receipt["labs"]:
        for edge in lab["comparison_sign_by_output_tags"].values():
            for settings in edge.values():
                assert all(np.asarray(table).sum() == CAL for table in settings.values())
        for board in lab["boards"]:
            p = board["panels"]["0"]
            assert board["ages"] == AGES[board["cells"]]
            assert all(sum(x["source"]["X"]) == N and sum(x["uniform"]["sector"]) == N
                       for x in p["reads"].values())
            if board["cells"] == 1:
                assert p["near_hop_fit"]["compatible"] and not p["near_chord_fit"]["compatible"]
                assert p["all_clock_gradients_compatible"]
                for i, v in enumerate(p["net_outflow_99"]):
                    assert v[0] <= int(i==0)-1/12 <= v[1]
            else:
                assert not p["far_hop_fit"]["compatible"]
            assert p["max_finite_minus_stationary"] < 1e-8
        for name, region in lab["changed_output_cell_clocks"].items():
            assert region[0]["clock_99"][0] > 1, name


def test_antipodal_flux_on_all_cuts_and_the_gravity_clock_crosswalk():
    here = Path(__file__).resolve().parent
    source = json.loads((here / "results.json").read_text())
    other = here.parents[1] / "gravity_geometry/row26_stationarity/refined_geometry/shell-receipts.json"
    gravity = json.loads(other.read_text())["panels"]["resident_free"]["timed_edges"]
    b = cell()
    assert {str(e) for e in b.seams} == set(gravity)
    distances = shortest_path(b.adjacency(), unweighted=True).astype(int)
    assert np.all(distances[0] + distances[3] == 3)
    # Same complete AB-sign statistic, opposite one-marker transfer.
    edge = (0, 1)
    forward = one_contact(edge, 1, 0, "retained")
    back = one_contact(edge, 0, 1, "retained")
    idle = one_contact(edge, 0, 0, "retained")
    np.testing.assert_allclose(forward[1].sum(), .5)
    np.testing.assert_allclose(back[1].sum(), .5)
    np.testing.assert_allclose(forward[:, 1].sum(), .5)  # 10 -> 01
    np.testing.assert_allclose(back[:, 2].sum(), .5)     # 01 -> 10
    np.testing.assert_allclose(idle[1].sum(), 0)
    for read in gravity.values():
        assert read["interval"][0] <= 1.25 <= read["interval"][1]
    for lab in source["labs"]:
        paired = lab["boards"][0]["panels"]
        for r, boundary in enumerate((5, 10, 5)):
            lo = hi = count = 0
            for home, anti in zip(paired["0"]["contacts"], paired["3"]["contacts"], strict=True):
                assert home["edge"] == anti["edge"]
                i, j = home["edge"]
                sign = int(distances[0, i] <= r) - int(distances[0, j] <= r)
                low0, high0 = home["outward_flux_99"]
                low3, high3 = anti["outward_flux_99"]
                a, bnd = sorted([sign*(low0-high3), sign*(high0-low3)])
                lo += a
                hi += bnd
                count += abs(sign)
            assert count == boundary
            assert .99847 < lo <= 1 <= hi < 1.00150
