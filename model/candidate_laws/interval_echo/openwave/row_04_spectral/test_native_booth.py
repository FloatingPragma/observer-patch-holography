import numpy as np
import pytest

from . import native_booth as booth
from .phase_reader import effects


@pytest.fixture(scope="module")
def material():
    trees = []
    for level in range(3):
        board = booth.federation(level)
        heads, _ = booth.install(board, booth.triangles(board)[0])
        trees.append(booth.History(board, heads))
    return trees, booth.donor_selection(trees[0])["choices"]


def test_supported_native_columns_and_minimum_common_menu(material):
    assert booth.native_columns() == {"seam_dimension": 99, "arrow_columns": 18, "blank_reference_columns": 2}
    trees, choices = material
    result = booth.menu_census(trees, choices)
    assert result["tested_and_passing_by_size"] == [[1, 0], [42, 0], [861, 0], [11480, 1]]
    assert result["passing_menus"] == [[("head", (0, 5)), ("head", (1, 5)), ("occupation", 5)]]


def test_all_raw_branches_and_signed_spectator(material):
    trees, choices = material
    assert [len(t.paths) for t in trees] == [32, 70, 70]
    for tree in trees:
        identity = np.eye(len(tree.paths), dtype=int)
        for choice in choices:
            result, accepted, labels = booth.codes(tree, choice)
            assert len(labels) == len(set(labels)) == 8
            projectors = [np.diag((result == code).astype(int)) for code in range(8)]
            np.testing.assert_array_equal(sum(projectors), identity)
            left, right = [tree.index[tuple(w)] for w in choice["paths"]]
            assert np.flatnonzero(result == accepted).tolist() == sorted([left, right])
            # The entire two-tip matrix algebra, including its off-diagonal
            # phase or a correlation to a spectator, survives the raw record.
            coherence = np.outer(identity[:, left], identity[:, right])
            np.testing.assert_array_equal(sum(p @ coherence @ p for p in projectors), coherence)
            np.testing.assert_array_equal(projectors[accepted] @ coherence, coherence)
            overlap = identity[:, left] - identity[:, right]
            np.testing.assert_array_equal(tree.twice_scaled @ overlap, overlap)
            # Exposing the actual head on (5,9) records which leaf and erases the coherence.
            first_leaf = np.diag([int((5, 9) in {booth.edge(a, b) for a, b in zip(w, w[1:])})
                                  for w in tree.paths])
            second = identity - first_leaf
            np.testing.assert_array_equal(first_leaf @ coherence @ first_leaf + second @ coherence @ second, 0)


def test_immediate_booth_acceptance_cannot_resolve_relative_phase(material):
    trees, choices = material
    for tree in trees:
        for choice in choices:
            codes, accepted, _ = booth.codes(tree, choice)
            location = np.diag((codes == accepted).astype(int))
            signed_click = effects(tree, choice["paths"], -1)[-1]
            left, right = (tree.index[tuple(path)] for path in choice["paths"])
            for relative_sign, expected_click in ((1, 0), (-1, 1/8)):
                # Integer amplitudes and a dyadic click effect give exact probabilities.
                ray = np.zeros(len(codes), dtype=int)
                ray[left], ray[right] = 1, relative_sign
                after = location @ ray
                np.testing.assert_array_equal(after, ray)
                assert (after @ signed_click @ after) / (ray @ ray) == expected_click
