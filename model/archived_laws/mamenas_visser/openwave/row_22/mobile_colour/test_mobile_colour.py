"""Six-level sign effects and an independent move-by-move balance check."""
import json
from fractions import Fraction
from itertools import combinations
from pathlib import Path

import numpy as np
from scipy.sparse.csgraph import shortest_path

from model.candidate_laws.mamenas_visser import candidate as law
from model.executable_model import carrier

HERE = Path(__file__).parent


def test_position_law_from_complete_six_level_service_and_both_public_signs():
    eye = np.eye(36)
    swap = eye.reshape(6, 6, 36).swapaxes(0, 1).reshape(36, 36)
    signs = [(eye + swap)/2, (eye - swap)/2]
    # Four distinct weights distinguish the two one-mark orientations and the
    # two equal-sector cases. This tests the operator identity on all inputs.
    projectors = [np.kron(p, q) for p in law.SECTORS for q in law.SECTORS]
    for edge in law.LABELLING:
        for order in (edge, edge[::-1]):
            pairs = [law.pair_kraus(law.seam_kraus(order, s)) for s in (0, np.sqrt(2))]
            for effect in projectors:
                measured = sum(m @ k.conj().T @ effect @ k @ m
                               for m, operators in zip(signs, pairs, strict=True) for k in operators)
                np.testing.assert_allclose(measured, (effect + swap @ effect @ swap)/2, atol=3e-14)
    for p in (0.25, 0.5):
        operators = [(np.sqrt(1-p)*eye + sign*np.sqrt(p)*swap)/np.sqrt(2) for sign in (1, -1)]
        np.testing.assert_allclose(sum(k.conj().T @ k for k in operators), eye, atol=2e-14)
        source = np.kron(np.eye(6)[5], np.eye(6)[1])
        for k in operators:
            assert abs(np.linalg.norm(projectors[1] @ k @ source)**2 - p/2) < 1e-15


def test_both_colours_contact_work_and_every_pixel_of_the_radial_transition():
    saved = json.loads((HERE / "results.json").read_text())
    board = carrier.cell()
    d = shortest_path(board.adjacency(), directed=False, unweighted=True).astype(int)
    pair_states = list(combinations(range(board.n), 2))
    assert [sum(d[a, b] == r for a, b in pair_states) for r in (1, 2, 3)] == [30, 30, 6]
    for colour, pair in (("trace", np.eye(3)), ("traceless", np.eye(3)[[1, 2, 0]])):
        ray = np.zeros((6, 6))
        ray[3:, 3:] = pair / np.sqrt(3)
        p_minus = np.linalg.norm(ray - ray.T)**2 / 4
        for x in pair_states:
            cost = 0.
            hits = {label: [0., 0., 0.] for label in ("native", "outward_half_acceptance")}
            for a, b in board.seams:
                present = int(a in x) + int(b in x)
                cost += (0., 0.5, p_minus)[present]
                moved = tuple(b if s == a else a if s == b else s for s in x)
                r, r1 = d[x], d[moved]
                for label, counts in hits.items():
                    p = 0.5
                    if label != "native" and r1 > r:
                        p /= 2
                    counts[r-1] += (1-p) / 30
                    counts[r1-1] += p / 30
            assert abs(cost-5 - float(Fraction(saved["minimum_pair_cost_minus_two_isolated_by_distance"]
                                               [colour][d[x]-1]))) < 1e-12
            for label, values in hits.items():
                record = saved[label]["one_offer_by_initial_distance"][str(d[x])]
                np.testing.assert_allclose(values, [float(Fraction(s)) for s in record["probabilities"]])
    assert saved["native"]["invariant_shell_probabilities"] == ["5/11", "5/11", "1/11"]
    assert saved["outward_half_acceptance"]["invariant_shell_probabilities"] == ["20/31", "10/31", "1/31"]
