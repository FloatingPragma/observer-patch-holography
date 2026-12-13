"""Independent checks on the inverse clock, signal range and loss of three triples."""

from itertools import combinations, product
import json
from pathlib import Path

import networkx as nx
import numpy as np
import pytest
from scipy.linalg import expm

from ...dynamics import Sector
from ...runner import check
from . import action, early, echo, groups, motion, onset, phase, charged


def receipt(module):
    return json.loads(Path(module.__file__).with_suffix(".json").read_text())


@pytest.mark.parametrize(
    "module", [action, phase, echo, motion, charged, groups, onset, early]
)
def test_receipt(module):
    check(module.read(), receipt(module))


def test_phase_errors():
    meter = receipt(phase)["active_meter"]
    for trial in receipt(phase)["trials"].values():
        gap = trial["active_gap"]
        g = meter["g"]
        for row in trial["cases"].values():
            seen = np.array(row["centre_at_three_four"])
            for signs in product((-1, 1), repeat=4):
                measured = seen + phase.ERROR * np.array(signs).reshape(2, 2)
                found, _, errors = phase.infer(g, gap, measured)
                true = np.exp(-1j * np.array(row["inferred_idle_angles"]))
                # At opposite corners the first inequality saturates analytically.
                # Check the equality as well as rounding in the linear solve.
                observed = abs(found - true)
                assert abs(observed[0] - errors[0]) < 1e-13
                assert observed[1] <= errors[1]
                assert max(errors) < 0.004
        cases = trial["cases"]
        m = np.array(cases["registered"]["centre_at_three_four"])
        n = np.array(cases["omit_left"]["centre_at_three_four"])
        np.testing.assert_allclose(m[0], n[0], atol=2e-13, rtol=0)
        assert max(abs(m[1] - n[1])) > 0.01


def test_independent_echo():
    # Same-charge marker, arbitrary constant fields. Project at first contact
    # and confirm no earlier joint return in direct registered matrix evolution.
    data = receipt(echo)
    for trial in [data["path"], data["reversed_order"], *data["layouts"]]:
        n = len(trial["owners"])
        edges = trial["ordered_edges"]
        cell = Sector(edges, {j: 1 + (j == 0) for j in range(n)}, tuple(range(n - 1)))
        gates = [expm(-1j * cell._generator(layer)) for layer in cell.layers]
        ix = [next(k for k, w in enumerate(cell.words) if w[i] == 2) for i in range(n)]
        for a, b, t, r, q, d in trial["records"]:
            v = np.eye(n)[:, ix[a]]
            for k in range(1, r + 1):
                v = gates[(k - 1) % len(gates)] @ v
                if k < t:
                    assert abs(v[ix[b]]) < 1e-13
                if k == t:
                    assert abs(v[ix[b]]) > 1e-8
                    v = v * (np.arange(n) == ix[b])
                if t < k < r:
                    assert abs(v[ix[a]]) < 1e-13
            assert abs(abs(v[ix[a]]) ** 2 - 2 ** (-q)) < 1e-13


def test_all_ordered_trees():
    # A star, a chain, and multi-branch trees, including off-path waits.
    from itertools import permutations

    for g in nx.generators.nonisomorphic_trees(5):
        if max(dict(g.degree()).values()) > 3:
            continue
        for e in permutations(g.edges):
            cal = echo.calendar(e)
            for a, b in permutations(g, 2):
                assert echo.echo(cal, a, b) == echo.predict(e, cal, a, b)


def test_weak_order_subspace():
    # The two weak alternatives share a boundary. The first and second contact
    # form a three-site sector with the omitted sibling's +1 at holder 6.
    for colour in (1, 2, 3):
        s = Sector(((6, 8), (3, 6)), {3: 5, 6: 4, 8: colour}, (-1, -2))
        order = [(5, 4, colour), (4, 5, colour)]
        inputs = np.eye(len(s.words))[:, [s.words.index(w) for w in order]]
        columns = np.column_stack([s.evolve(2, v) for v in inputs.T])
        fail = np.array([w[0] <= 3 for w in s.words])
        gram = columns[fail].conj().T @ columns[fail]
        np.testing.assert_allclose(
            gram, np.diag(receipt(early)["second_group_loss"]), atol=1e-13, rtol=0
        )
    r = receipt(early)
    assert max(r["original_class_and_groups"]) < 0.377


def test_enumerate_all_splits():
    for survey, row in zip(
        receipt(echo)["layouts"], receipt(groups)["layouts"], strict=True
    ):
        graph = nx.Graph(survey["ordered_edges"])
        splits = set()
        for leg in graph:
            g = graph.copy()
            g.remove_node(leg)
            if not nx.is_connected(g):
                continue
            for cuts in combinations(g.edges, 2):
                h = g.copy()
                h.remove_edges_from(cuts)
                parts = sorted(tuple(sorted(c)) for c in nx.connected_components(h))
                if all(len(p) == 3 for p in parts):
                    splits.add((leg, tuple(parts)))
        assert splits == {
            (p["peer"], tuple(map(tuple, p["triples"]))) for p in row["placements"]
        }
        # Independent uniform control on locations, without any colour labels.
        hit = total = 0
        for weak in combinations(range(10), 4):
            for upper in combinations(weak, 2):
                hit += int(
                    any(
                        leg in upper
                        and all(len(set(weak) & set(t)) == 1 for t in triples)
                        for leg, triples in splits
                    )
                )
                total += 1
        assert abs(hit / total - row["mixed"]["N"]["any_match"]) < 1e-12


def test_back_action():
    r = receipt(charged)
    for panel in r["layouts"]:
        assert min(min(t["joint_weight"]) for t in panel["joint"]) > 9e-4
        assert (
            max(
                abs(n["N"]["matched_enclosed"][0][0] - n["N"]["matched_enclosed"][1][0])
                for n in panel["profile"]
            )
            > 0.001
        )
        assert all(x[0] < 0 for x in panel["profile"][-1]["N"]["matched_enclosed"])
